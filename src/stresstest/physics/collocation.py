"""Direct-collocation optimal lap: free-optimal MGU-K deploy (Gate 1, section 5).

Pure solver (Rule 3: no I/O, no print, no plot). Where qss.py runs a FIXED deploy
policy and the three sweeps, this solves the minimum-lap-time optimal control
problem (OCP) with the deploy power free, subject to the energy regulations. It is
warm-started by the three-pass and returns the optimal speed, deploy and energy
profiles plus the lap time.

OCP (space domain, s in [0, L]; D5 formulation):

  states   v(s)   speed            [m/s]
           E(s)   ES usable charge [MJ]   (DC, measured at the CU-K HV DC bus)
           t(s)   wall clock       [s]
  controls P_k    MGU-K DC power   [kW]   signed: + deploy, - harvest
           P_ice  ICE brake power  [W]    0 .. P_ice,max(v)  (C5.2.3/4 ceiling)
           F_x    net long. force  [N]    drive(+)/brake(-)

  dynamics dv/ds = (F_x - F_res(v,theta)) / (m_eff * v)        eom.dv_ds
           dE/ds = - P_k / (1000 * v)                          DC ledger
           dt/ds = 1 / v

  objective  min  T = int_0^L (1/v) ds   + eps * int (dP_k/ds)^2 ds

  path constraints
    C2  deploy cap      P_k <= deploy_cap(v)           C5.2.8 i (inactive quali)
    C2' abs DC cap      |P_k| <= ers_abs_cap_kw        C5.2.7  (caller, rulebook)
    C3  powertrain      F_x <= eta_dt*(P_ice + P_k,mech)/v           powertrain
                        P_k,mech = 1e3*(c*P_k - (1/c - c)*softplus(-P_k)),
                        c = eff_corr: deploy c*P_k, harvest P_k/c (C5.2.21,
                        'or its inverse'), smoothed at P_k = 0 (see _drive_force).
    C4  torque cap      -tq_har(v) <= P_k <= tq_dep(v) C5.2.11 (500 Nm mech,
                        crank-referenced; DC form, asymmetric via C5.2.21).
                        Caller-supplied tables; None -> not enforced.
    C5  grip circle     F_x^2 + (m v^2 |kappa|)^2 <= (mu N)^2   grip (squared form)
    C6  SoC window      0 <= E <= soc_window_mj         C5.2.9 (caller, rulebook) as box
    C7  recharge/lap    int max(-P_k,0)/(1000 v) ds <= R_cap   C5.2.10 (swept)
    C8  ICE ceiling     0 <= P_ice <= P_ice,max(v)      C5.2.3/4
    boundary  v periodic (flying lap);  E(0)=e_start (full);  E(L) free (quali);
              t(0)=0.

  Tier: this is the T2 legal bound (D1, Rule 22) -- max legal deploy energy,
  optimally placed. Harvest is placed freely but falls under braking anyway
  (deploy where F_x is already brake-saturated cannot raise v and only burns the
  cap), so no harvest<=braking-power complementarity is imposed; the caller checks
  the harvested energy against the available braking energy as a boolean (slack on
  a quali lap). T1 realistic would add that link.

Envelope mode (D-A, Option B; epsilon-constraint method, Haimes, Lasdon & Wismer,
IEEE Trans. SMC 1(3) 1971; Miettinen, Nonlinear Multiobjective Optimization 1999
s3.2). With an EnvelopeSpec the objective is swapped for a hazard metric on a node
window W while every constraint above is kept, and the regularised lap time is
held as a budget:

    T(L) + eps_f * R(P_k)  <=  J*_reg + delta_T        (eps_f = reference final eps)

  max side  phi = m + (1/beta) ln sum_W exp(beta (v_i - m)),  m = max_W v_i
            (shifted log-sum-exp: exponents <= 0, no overflow; max <= phi <=
            max + ln(n)/beta, Boyd & Vandenberghe 2004 s3.1.5; beta = ln(n)/bias)
  min side  minimise the same phi (LSE >= max, so the exact peak found is within
            ln(n)/beta above the local min-max: one-sided, conservative)

T(L) replaces the Simpson sum J because the HS defect on t integrates the same
Simpson term, so T[N] == J at any converged point. The budget is on J_reg, not on
T(L) alone: dropping the switching penalty from the budget would let the optimiser
chatter energy into W (eps -> 0, Debug #4) and the envelope would no longer be
comparable to the reference (Debug #8). Single stage at eps_f, warm-started from
the reference's full solution. Each result is a LOCAL optimum, so the reported max
is a lower bound on the true supremum (and the min an upper bound on the infimum).
The budget dual is d(phi*)/d(delta_T) (envelope theorem; Bryson & Ho 1975 s1.3).

Transcription: Hermite-Simpson separated (controls at nodes and interval
midpoints), on a uniform periodic mesh. Singular arcs (P_k enters H linearly ->
bang-bang-singular) are handled by the eps control-rate penalty with a two-stage
solve: stage 1 at eps = eps_coef * h (mesh-scaled, so the chatter suppression does
not weaken as the mesh refines), stage 2 polish at eps = 0 warm-started by stage 1
(recovers the unbiased switch locations the penalty shifts). References: Betts,
Practical Methods for Optimal Control 2e (SIAM 2010) Ch.4; Limebeer, Perantoni &
Rao, Int. J. Control 87(10) 2014 (the F1 ERS bang-singular precedent); Bryson & Ho,
Applied Optimal Control 1975 (generalised Legendre-Clebsch).

The v-dependent regulation caps P_ice,max(v) and deploy_cap(v) reach the solver as
tabulated (v_grid, *_grid) pairs and are embedded as CasADi b-spline interpolants
(their gear/fuel/speed kinks are thereby lightly splined -- disclosed, Rule 24).
The caller builds the tables with the real gearsel + powertrain + rulebook kernels
so this file stays rulebook-free (Rule 23). The force/resistance expressions below
mirror eom.py / grip.py / powertrain.py exactly and are checked against them by the
caller's equivalence test (Rule 28).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

try:
    import casadi as ca
except ImportError as e:  # pragma: no cover - dependency guard
    raise ImportError(
        "collocation.py needs CasADi (declare in pyproject; Python 3.12). "
        "pip install casadi") from e

from .eom import C_RR_DEFAULT, effective_mass
from .grip import G_STD

PK_REF_KW = 350.0             # kW; scale of the MGU-K power in the eps switching
                              # penalty (numerical conditioning only, NOT the legal
                              # cap). Fixed across rule versions on purpose: tying it
                              # to C5.2.7 would give an R27 run (375 kW) 0.87x the
                              # regularisation and confound R26-vs-R27 comparisons.
FX_REF = 1.0e4                # N; scale of the longitudinal-force decision variable
                              # (numerical conditioning only, not physics)
# IPOPT termination policy for reference, mesh and envelope solves (D-A decision 7,
# made the standard for every solve the drivers run; v15). IPOPT's own acceptable
# heuristic is ON by default (acceptable_iter 15, acceptable_tol 1e-6, constraint
# violation up to 1e-2); these registered criteria replace it with a feasibility
# bound fit for a legality claim. Validated: Group 8 (within 0.02 km/h of 5000-
# iteration envelope runs); D-C chain (tight solves end in 58-334 iterations where
# strict ones failed at 5000; re-polishing every chain lap moved it <= 1.5 ms).
# The kernel default (ipopt_options=None) is unchanged: callers pass this.
ACCEPTABLE_TIGHT = dict(
    acceptable_tol=1e-4,                    # overall scaled NLP error
    acceptable_dual_inf_tol=1e-4,           # dual infeasibility (the crawl)
    acceptable_constr_viol_tol=1e-8,        # feasibility -- the legality claim
    acceptable_compl_inf_tol=1e-6,          # complementarity
    acceptable_obj_change_tol=1e-7,         # relative objective change / iteration
    acceptable_iter=15)                     # all held for 15 consecutive iterations

MODEL_FORM = "c5221inv"       # tag of the force model a saved lap was solved with:
                              # C5.2.21 inverse for harvest (P_k/0.97). Laps solved
                              # before this fix (0.97 P_k for both signs) carry no
                              # tag; drivers keep the two in separate folders and
                              # refuse to mix them.


@dataclass(frozen=True)
class CollocationResult:
    s: np.ndarray             # node mesh, m (0 .. L, N+1 nodes)
    v: np.ndarray             # optimal speed, m/s (node values; v[-1]==v[0])
    E: np.ndarray             # ES charge, MJ
    t: np.ndarray             # elapsed time, s
    p_k: np.ndarray           # optimal MGU-K DC power, kW (signed)
    p_ice: np.ndarray         # ICE power, W
    f_x: np.ndarray           # net longitudinal force, N
    lap_time_s: float         # T = t[-1]
    deploy_mj: float          # int max(P_k,0)/(1000 v) ds
    harvest_mj: float         # int max(-P_k,0)/(1000 v) ds
    e_drawdown_mj: float      # E[0] - min(E)
    recharge_cap_mj: float    # the C5.2.10 cap used this solve
    eps_final: float          # eps of the final (polish) stage
    iters: int                # IPOPT iterations (final stage)
    success: bool             # IPOPT converged (final stage)
    recharge_shadow_s_per_mj: float   # shadow price of the C5.2.10 cap:
                              # -dT/d(R_cap) = marginal lap-time value of 1 MJ of
                              # recharge allowance (>0 when the cap binds; ~0 when
                              # slack). The dominant component of lambda_E. NaN in
                              # the validation leg (energy constraints off).
    # --- added for the D-A envelope (defaults keep older constructors valid) ---
    p_km: np.ndarray | None = None    # midpoint MGU-K DC power, kW (N values)
    f_xm: np.ndarray | None = None    # midpoint net longitudinal force, N
    reg_penalty: float = float("nan")  # R = sum ((dP_k)/PK_REF_KW)^2 (unscaled)
    j_reg: float = float("nan")       # T(L) + eps_final * R  (the budgeted quantity)
    phi_exact_ms: float = float("nan")    # envelope only: exact max v over W, m/s
    budget_dual: float = float("nan")     # envelope only: |d phi*/d delta_T|,
                                          # (m/s)/s; NaN outside envelope mode
    envelope_sense: str | None = None     # "max" / "min" / None (min-time)
    return_status: str = ""               # IPOPT return_status of the final stage
                                          # ("Solve_Succeeded", or
                                          # "Solved_To_Acceptable_Level": IPOPT's
                                          # acceptable heuristic is ON by default
                                          # (acceptable_iter 15, acceptable_tol
                                          # 1e-6); ipopt_options={"acceptable_iter":
                                          # 0} turns it off)
    # --- final-stage termination quality (read after the solve; values only) ---
    constr_viol: float = float("nan")     # max violation of ANY constraint at the
                                          # returned point, unscaled, from g and its
                                          # bounds directly (IPOPT's bound_relax_factor
                                          # 1e-8 allows ~1e-8 x |bound| at actives)
    inf_du: float = float("nan")          # IPOPT dual infeasibility, last iteration


@dataclass(frozen=True)
class EnvelopeSpec:
    """Hazard-envelope solve (module docstring, Envelope mode).

    nodes    unique node indices of the window W (0..N-1; the caller resolves a
             window that wraps across s = 0).
    sense    "max": raise the peak speed in W; "min": lower it (both via the
             shifted LSE surrogate; the exact max over W is what is reported).
    j_budget s; the ceiling on T(L) + eps * R, i.e. J*_reg + delta_T.
    eps      the eps the budget is defined at -- MUST equal the reference's
             eps_final, or the budget is not comparable (Debug #8).
    lse_bias_ms  m/s; the LSE upper-bias bound ln(n)/beta sets beta (max side
             and min side). Disclosed knob (Rule 24)."""
    nodes: np.ndarray
    sense: str
    j_budget: float
    eps: float
    lse_bias_ms: float = 0.1


def _interp(name, v_grid, y_grid, kind="bspline"):
    """CasADi interpolant y(v). 'bspline' (smooth C2) for genuinely smooth caps;
    'linear' for piecewise-linear regulation caps (e.g. the C5.2.8 deploy curve),
    where a spline would round the kink and overshoot the legal value."""
    return ca.interpolant(name, kind, [np.asarray(v_grid, float)],
                          np.asarray(y_grid, float))


def _grip_sq_margin(m, v, kappa, theta, mu, q_l, g, f_x):
    """Friction circle (grip.max_long_force squared form), NORMALISED to O(1):

        1 - (F_y^2 + F_x^2) / (mu N)^2  >= 0

    Mathematically identical to (mu N)^2 - F_y^2 - F_x^2 >= 0 (divide by the strictly
    positive (mu N)^2), but dimensionless and O(1). The raw form has magnitude
    (mu N)^2 ~ 1e8-1e9 at racing speed, so a 1%-infeasible warm-start node reads as a
    ~1e7 constraint violation that, sitting next to O(1-100) dynamics defects, wrecks
    IPOPT's KKT conditioning and stalls it in restoration. Normalising is standard
    practice (Betts 2010, scale constraints to O(1)). F_y = m v^2 |kappa|; |kappa|
    enters only squared so its sign is irrelevant."""
    N = m * g * ca.cos(theta) + q_l * v * v
    cap_sq = (mu * N) ** 2
    fy_sq = (m * v * v) ** 2 * kappa ** 2
    return 1.0 - (fy_sq + f_x ** 2) / cap_sq


def _drive_force(v, p_ice_w, p_k_kw, eta_dt, eff_corr):
    """powertrain.drive_force mirror, smoothed at P_k = 0:

        eta_dt (P_ice + 1e3 (c P_k - (1/c - c) softplus(-P_k))) / v,   c = eff_corr.

    Exact form (powertrain.drive_force): crank power c*P_k when deploying, P_k/c
    when harvesting (C5.2.21 inverse, mechanical -> DC), i.e.
    c*P_k - (1/c - c)*max(-P_k, 0). The max() has a kink at P_k = 0 (the Debug #7
    family for IPOPT), so it is replaced by the SAME softplus as the C5.2.10
    recharge integrand (beta 1.5 kW^-1, disclosed knob, Rule 24). Since
    0 <= softplus(x) - max(x,0) <= ln2/beta, the crank power is under-stated by at
    most (1/c - c) ln2/beta = 0.0609 * 0.462 kW = 28 W, at P_k = 0 only, decaying
    as exp(-beta |P_k|): conservative (a lower force ceiling) and below 1e-12
    relative for |P_k| >= 20 kW. A split P_dep/P_har formulation (exact, linear)
    was rejected: equal deploy and harvest leave E and net P_k unchanged, a flat
    KKT direction wherever the force bound is slack (Debug #12 family)."""
    p_mech = eff_corr * p_k_kw - (1.0 / eff_corr - eff_corr) * _softplus(-p_k_kw)
    return eta_dt * (p_ice_w + p_mech * 1.0e3) / v


def solve_collocation(
    s, kappa, theta, m, mu, q_l, q_d, *,
    v_grid, pice_max_grid, deploy_cap_grid,
    torque_cap_dep_grid=None, torque_cap_har_grid=None,
    v_warm, pk_warm,
    recharge_cap_mj, ers_abs_cap_kw, soc_window_mj, e_start=None,
    eta_dt=0.95, eff_corr=0.97, c_rr=C_RR_DEFAULT, g=G_STD, gamma=0.0,
    v_floor=5.0, eps_coef=0.3, polish=True, polish_ratio=10.0,
    fixed_pk=None, max_iter=3000, tol=1e-7, verbose=False,
    envelope=None, warm=None, ipopt_options=None,
):
    """Solve the Gate-1 optimal-lap OCP. s, kappa, theta: node arrays (SI, theta
    rad), s[0]=0, uniform, NON-wrapped (node N at s=L). v_warm, pk_warm: three-pass
    warm-start on the same nodes (m/s, kW). v_grid/pice_max_grid/deploy_cap_grid:
    tabulated caps (m/s; W; kW) for the interpolants. recharge_cap_mj (C5.2.10),
    ers_abs_cap_kw (C5.2.7) and soc_window_mj (C5.2.9) are REQUIRED and come from the
    loaded rulebook via the caller -- no defaults, so a missing value fails loudly
    instead of silently using one rule version's number (Rule 23).
    e_start defaults to a full store (soc_window_mj).

    fixed_pk (optional): if given, P_k is pinned to this node array instead of
    being free -- the VALIDATION leg (reproduce the three-pass under its own fixed
    deploy). Returns CollocationResult. Raises RuntimeError on solver failure.

    envelope (optional EnvelopeSpec): hazard-envelope solve (module docstring).
    Requires warm (a CollocationResult of the reference lap on the SAME mesh, with
    p_km/f_xm), the free-deploy leg, and envelope.eps == the reference eps_final.
    Single stage, no polish. ipopt_options (dict, default None) is merged into the
    IPOPT options of every stage -- e.g. the envelope driver's pre-registered
    'acceptable' termination criteria; None leaves the solve bit-identical.
    warm may also be passed without envelope to start a
    min-time solve from a full previous solution.
    """
    if envelope is not None:
        if warm is None or warm.p_km is None:
            raise ValueError("envelope mode needs warm=<reference CollocationResult "
                             "with p_km/f_xm on the same mesh>")
        if fixed_pk is not None:
            raise ValueError("envelope mode is a free-deploy solve (fixed_pk=None)")
        if envelope.sense not in ("max", "min"):
            raise ValueError(f"envelope.sense must be 'max' or 'min', "
                             f"got {envelope.sense!r}")
        if not np.isclose(envelope.eps, warm.eps_final, rtol=1e-12, atol=0.0):
            raise ValueError("envelope.eps must equal the reference eps_final "
                             f"({envelope.eps!r} vs {warm.eps_final!r}): the budget "
                             "would not be comparable (Debug #8)")
    s = np.asarray(s, float)
    kappa = np.asarray(kappa, float)
    theta = np.asarray(theta, float)
    N = len(s) - 1                      # intervals; nodes 0..N, node N at s=L
    h = float(s[1] - s[0])
    m_eff = effective_mass(m, gamma)
    if e_start is None:
        e_start = soc_window_mj
    enforce_energy = fixed_pk is None   # off in the validation leg (dynamics only)

    pice_max = _interp("pice_max", v_grid, pice_max_grid, "bspline")
    deploy_cap = _interp("deploy_cap", v_grid, deploy_cap_grid, "linear")
    # C4 torque caps (C5.2.11): DC-power equivalents of the 500 Nm mechanical
    # torque limit, asymmetric deploy vs harvest via the C5.2.21 0.97 correction.
    # Linear interpolant (a b-spline would round the kink and overshoot the legal
    # torque -- same reasoning as deploy_cap). The caller must clip the tables at
    # the C5.2.7 cap: unclipped they sawtooth at every upshift, and those steep,
    # discontinuous (inactive) gradients stall IPOPT's barrier subproblem.
    # Omitted (None) -> C4 not enforced.
    tq_cap_dep = (_interp("tq_dep", v_grid, torque_cap_dep_grid, "linear")
                  if torque_cap_dep_grid is not None else None)
    tq_cap_har = (_interp("tq_har", v_grid, torque_cap_har_grid, "linear")
                  if torque_cap_har_grid is not None else None)

    opti = ca.Opti()
    V = opti.variable(N + 1)
    E = opti.variable(N + 1)
    T = opti.variable(N + 1)
    Pk = opti.variable(N + 1)
    # Fx is ~1e4 N; the decision variable is the O(1) scaled force FxS = Fx/FX_REF
    # (variable scaling, Betts 2010) so IPOPT's steps are not dominated by it.
    FxS = opti.variable(N + 1)
    Fx = FX_REF * FxS
    # midpoint controls (Hermite-Simpson separated)
    Pkm = opti.variable(N)
    FxmS = opti.variable(N)
    Fxm = FX_REF * FxmS
    # ICE is NOT a free variable: per the OCP (legal-worst-case = what min-time
    # wants) it sits at the C5.2.3/4 fuel-flow ceiling whenever propelling, and ICE
    # fuel energy is not in the ES ledger, so pinning P_ice = pice_max(v) only sets
    # the tractive-force CEILING (actual force is the control Fx, which goes negative
    # to brake). Making P_ice free instead added a badly-scaled (~1e5 W) slack
    # variable that left the KKT system degenerate under a fixed deploy. pice_max(v)
    # is used directly in the C3 powertrain constraint below.

    J = 0
    harvest_int = 0
    for k in range(N):
        theta_k = theta[k]
        thk1 = theta[k + 1]
        thm = 0.5 * (theta_k + thk1)       # midpoint grade (linear in s)
        xk = ca.vertcat(V[k], E[k], T[k])
        xk1 = ca.vertcat(V[k + 1], E[k + 1], T[k + 1])
        fk = _node_rhs(V[k], Pk[k], Fx[k], m, m_eff, q_d, q_l, c_rr, g, theta_k)
        fk1 = _node_rhs(V[k + 1], Pk[k + 1], Fx[k + 1], m, m_eff, q_d, q_l, c_rr,
                        g, thk1)
        xm = 0.5 * (xk + xk1) + (h / 8.0) * (fk - fk1)
        fm = _node_rhs(xm[0], Pkm[k], Fxm[k], m, m_eff, q_d, q_l, c_rr, g, thm)
        opti.subject_to(xk1 - xk == (h / 6.0) * (fk + 4 * fm + fk1))
        # Simpson quadrature of the min-time integrand 1/v
        J += (h / 6.0) * (1.0 / V[k] + 4.0 / xm[0] + 1.0 / V[k + 1])
        # recharge integral int max(-P_k,0)/(1000 v) ds, Simpson, smooth max
        hk = lambda p, v: _softplus(-p) / (1000.0 * v)
        harvest_int += (h / 6.0) * (hk(Pk[k], V[k]) + 4 * hk(Pkm[k], xm[0])
                                    + hk(Pk[k + 1], V[k + 1]))

    # ---- path constraints over all nodes (and midpoints where they bind) ----
    for k in range(N + 1):
        vk = V[k]
        opti.subject_to(vk >= v_floor)
        # C2 deploy cap (C5.2.8 inactive) + C2' abs DC cap both sides (C5.2.7).
        # The explicit +ERS cap also clamps any b-spline overshoot at the curve's
        # C5.2.7-cap kink, so P_k stays provably legal. SKIPPED in the validation leg:
        # there P_k is pinned to the three-pass deploy (already legal by the same
        # cap at the three-pass v); re-imposing the cap at the INTERPOLATED v makes
        # the pin and the cap conflict at deploy transitions -> infeasible.
        if fixed_pk is None:
            opti.subject_to(Pk[k] <= deploy_cap(vk))
            opti.subject_to(opti.bounded(-ers_abs_cap_kw, Pk[k], ers_abs_cap_kw))
        # C4 MGU-K torque cap (C5.2.11, 500 Nm mech, crank-referenced). DC-power
        # form, asymmetric via C5.2.21. Deploy: P_k <= tq_cap_dep(v); harvest:
        # P_k >= -tq_cap_har(v). Enforced in BOTH legs (a real mechanical limit
        # the pinned three-pass deploy also obeys; linear in P_k, so it never
        # conflicts with a legal pin the way the re-interpolated deploy cap does).
        if tq_cap_dep is not None:
            opti.subject_to(Pk[k] <= tq_cap_dep(vk))
            opti.subject_to(Pk[k] >= -tq_cap_har(vk))
        # C3 powertrain ceiling on the tractive force (ICE pinned at pice_max(v))
        opti.subject_to(FxS[k] <= _drive_force(vk, pice_max(vk), Pk[k], eta_dt,
                                               eff_corr) / FX_REF)
        # C5 grip circle (squared)
        opti.subject_to(_grip_sq_margin(m, vk, kappa[k], theta[k], mu, q_l, g,
                                        Fx[k]) >= 0)
        # C6 SoC window as box bounds (E(0)=full enforced below). Off in the
        # validation leg: the three-pass ignores the budget, so pinning its
        # over-deploy under E>=0 is (correctly) infeasible -- the leg checks the
        # longitudinal dynamics + grip + powertrain only.
        if enforce_energy:
            opti.subject_to(opti.bounded(0.0, E[k], soc_window_mj))
    # midpoint grip + powertrain + caps (keep the relaxation honest between nodes)
    for k in range(N):
        thm = 0.5 * (theta[k] + theta[k + 1])
        km = 0.5 * (kappa[k] + kappa[k + 1])
        vm = 0.5 * (V[k] + V[k + 1]) + (h / 8.0) * (
            _node_rhs(V[k], Pk[k], Fx[k], m, m_eff, q_d, q_l, c_rr, g, theta[k])[0]
            - _node_rhs(V[k + 1], Pk[k + 1], Fx[k + 1], m, m_eff, q_d, q_l, c_rr,
                        g, theta[k + 1])[0])
        if fixed_pk is None:        # pinned & legal in the validation leg (see C2)
            opti.subject_to(Pkm[k] <= deploy_cap(vm))
            opti.subject_to(opti.bounded(-ers_abs_cap_kw, Pkm[k], ers_abs_cap_kw))
        if tq_cap_dep is not None:                       # C4 at midpoints
            opti.subject_to(Pkm[k] <= tq_cap_dep(vm))
            opti.subject_to(Pkm[k] >= -tq_cap_har(vm))
        opti.subject_to(FxmS[k] <= _drive_force(vm, pice_max(vm), Pkm[k], eta_dt,
                                                eff_corr) / FX_REF)
        opti.subject_to(_grip_sq_margin(m, vm, km, thm, mu, q_l, g, Fxm[k]) >= 0)

    # ---- boundary ----
    opti.subject_to(V[N] == V[0])            # periodic speed (flying lap)
    opti.subject_to(T[0] == 0.0)
    recharge_con = None
    if enforce_energy:
        opti.subject_to(E[0] == e_start)     # full store (quali outlap fill)
        recharge_con = harvest_int <= recharge_cap_mj     # C7 C5.2.10
        opti.subject_to(recharge_con)

    # ---- fixed-deploy validation leg ----
    if fixed_pk is not None:
        fp = np.asarray(fixed_pk, float)
        for k in range(N + 1):
            opti.subject_to(Pk[k] == fp[k])
        for k in range(N):
            opti.subject_to(Pkm[k] == 0.5 * (fp[k] + fp[k + 1]))

    # ---- warm start (three-pass) ----
    vw = np.asarray(v_warm, float)
    pw = np.asarray(pk_warm, float)
    # clip the warm deploy to the C4 torque caps on the numpy grid (the three-pass
    # ignores C5.2.11, so at low-speed nodes its deploy can start above tq_dep and
    # feed IPOPT a C4-infeasible point -- same precaution as the Fx grip/power clip
    # below). Uses the raw grids, not the CasADi interpolants.
    if torque_cap_dep_grid is not None:
        pw = np.clip(pw, -np.interp(vw, v_grid, torque_cap_har_grid),
                     np.interp(vw, v_grid, torque_cap_dep_grid))
    opti.set_initial(V, vw)
    opti.set_initial(Pk, pw)
    opti.set_initial(Pkm, 0.5 * (pw[:-1] + pw[1:]))
    # Fx warm start CONSISTENT with the warm v(s): back it out of the EOM,
    # m_eff v dv/ds = Fx - F_res (eom.dv_ds), with dv/ds a periodic central
    # difference, then clip to the powertrain ceiling and the grip circle. Starting
    # Fx at 0 (and the midpoint controls at their default 0) put every v-defect ~m/s
    # out and fed the eps penalty fake 350->0->350 chatter, which on the real lap
    # threw IPOPT into a failed restoration.
    vu = vw[:N]                                    # unique nodes (node N == node 0)
    dvds = (np.roll(vu, -1) - np.roll(vu, 1)) / (2.0 * h)
    dvds = np.append(dvds, dvds[0])
    n_load = m * g * np.cos(theta) + q_l * vw ** 2
    f_res = q_d * vw ** 2 + c_rr * n_load + m * g * np.sin(theta)
    fx0 = m_eff * vw * dvds + f_res
    p_ice0 = np.interp(vw, v_grid, pice_max_grid)
    pw_mech = np.where(pw >= 0.0, eff_corr * pw, pw / eff_corr)   # C5.2.21 exact
    fx0 = np.minimum(fx0, eta_dt * (p_ice0 + pw_mech * 1.0e3) / vw)
    fx_lim = np.sqrt(np.clip((mu * n_load) ** 2 - (m * vw ** 2 * kappa) ** 2,
                             0.0, None))
    fx0 = np.clip(fx0, -fx_lim, fx_lim)
    opti.set_initial(FxS, fx0 / FX_REF)
    opti.set_initial(FxmS, 0.5 * (fx0[:-1] + fx0[1:]) / FX_REF)
    # E warm: integrate the warm deploy as a drawdown from full (dE = -P_k/(1000 v)
    # ds, deploy only in the guess), clipped to the window -- a feasible-ish E path
    # so IPOPT does not repair every energy defect from a flat start.
    de = -np.maximum(pw, 0.0) / (1000.0 * vw) * h
    e_guess = np.clip(e_start + np.concatenate([[0.0], np.cumsum(de[:-1])]),
                      0.0, soc_window_mj)
    opti.set_initial(E, e_guess)
    # t warm start: trapezoid of 1/v (consistent with dt/ds = 1/v)
    opti.set_initial(T, np.concatenate(
        [[0.0], np.cumsum(0.5 * (1.0 / vw[:-1] + 1.0 / vw[1:]) * h)]))
    # full warm start from a previous solution on the same mesh (envelope mode, or
    # an explicit restart): overrides the three-pass guesses above.
    if warm is not None:
        if len(warm.v) != N + 1 or warm.p_km is None or len(warm.p_km) != N:
            raise ValueError("warm result is not on this mesh (or lacks p_km/f_xm)")
        opti.set_initial(V, warm.v)
        opti.set_initial(E, warm.E)
        opti.set_initial(T, warm.t)
        opti.set_initial(Pk, warm.p_k)
        opti.set_initial(Pkm, warm.p_km)
        opti.set_initial(FxS, warm.f_x / FX_REF)
        opti.set_initial(FxmS, warm.f_xm / FX_REF)

    def _reg():
        seq = []
        for k in range(N):
            seq.append(Pk[k]); seq.append(Pkm[k])
        seq.append(Pk[N])
        # normalise the jump by PK_REF_KW so the penalty is O(1) per switch
        # (not O(350^2) in kW) -- otherwise it swamps the ~90 s lap objective on
        # a many-corner circuit and destabilises IPOPT's restoration phase.
        return sum(((seq[i + 1] - seq[i]) / PK_REF_KW) ** 2
                   for i in range(len(seq) - 1))

    # ---- envelope mode: hazard objective + J_reg budget (module docstring) ----
    env_obj = None
    budget_con = None
    phi_expr = None
    if envelope is not None:
        w = np.unique(np.asarray(envelope.nodes, int))
        if w.size < 2 or w.min() < 0 or w.max() > N - 1:
            raise ValueError("envelope.nodes must be >= 2 unique indices in 0..N-1")
        Vw = ca.vertcat(*[V[int(i)] for i in w])
        beta = float(np.log(w.size) / envelope.lse_bias_ms)
        mshift = ca.mmax(Vw)
        phi_expr = mshift + ca.log(ca.sum1(ca.exp(beta * (Vw - mshift)))) / beta
        # max side: maximise the LSE. min side: MINIMISE the same LSE -- since
        # LSE >= max, the solution's exact peak is within ln(n)/beta ABOVE the local
        # min-max (one-sided, conservative: it can only narrow the envelope). An
        # epigraph (min z s.t. v_i <= z) was tried first and stalled IPOPT from the
        # warm start: ~n near-zero slacks plus a free unit-gradient scalar wrecked
        # the KKT conditioning (same family as Debug #7).
        env_obj = -phi_expr if envelope.sense == "max" else phi_expr
        budget_con = T[N] + envelope.eps * _reg() <= envelope.j_budget
        opti.subject_to(budget_con)

    def _run(eps, obj=None):
        if obj is not None:
            Jtot = obj
        else:
            Jtot = J
            if eps > 0:
                Jtot = J + eps * _reg()
        opti.minimize(Jtot)
        ip = {"print_level": 5 if verbose else 0, "max_iter": max_iter,
              "tol": tol, "mu_strategy": "adaptive", "mumps_mem_percent": 200}
        if ipopt_options:
            ip.update(ipopt_options)
        opti.solver("ipopt", {"print_time": False}, ip)
        try:
            return opti.solve()
        except RuntimeError:
            # on failure, surface which constraints are most violated (by the line
            # of code where subject_to was called) so the infeasibility can be
            # located instead of guessed.
            if verbose:
                try:
                    print("\n==== most-violated constraints (threshold 10) ====")
                    opti.debug.show_infeasibilities(10.0)
                except Exception:
                    pass
            raise

    def _extract(sol, eps_f):
        """Pull a full result dict from a solved Opti (so a failed polish can fall
        back to the stage-1 values already captured)."""
        if recharge_con is not None:
            try:
                sh = abs(float(sol.value(opti.dual(recharge_con))))
            except Exception:
                sh = float("nan")
        else:
            sh = float("nan")
        bd = float("nan")
        if budget_con is not None:
            try:
                bd = abs(float(sol.value(opti.dual(budget_con))))
            except Exception:
                pass
        st = sol.stats()
        try:
            g, lbg, ubg = (np.atleast_1d(np.asarray(sol.value(e), float)).ravel()
                           for e in (opti.g, opti.lbg, opti.ubg))
            cv = max_violation(g, lbg, ubg)
        except Exception:
            cv = float("nan")
        its = st.get("iterations", {}) or {}
        idu = list(its.get("inf_du", []))
        return dict(
            constr_viol=cv, inf_du=float(idu[-1]) if idu else float("nan"),
            v=np.atleast_1d(sol.value(V)).ravel(),
            E=np.atleast_1d(sol.value(E)).ravel(),
            t=np.atleast_1d(sol.value(T)).ravel(),
            p_k=np.atleast_1d(sol.value(Pk)).ravel(),
            f_x=np.atleast_1d(sol.value(Fx)).ravel(),
            p_km=np.atleast_1d(sol.value(Pkm)).ravel(),
            f_xm=np.atleast_1d(sol.value(Fxm)).ravel(),
            eps_final=eps_f, shadow=sh, budget_dual=bd,
            iters=int(st.get("iter_count", -1)),
            success=bool(st.get("success", False)),
            return_status=str(st.get("return_status", "")))

    if envelope is not None:
        # single stage at the reference's final eps, warm-started at the reference
        sol = _run(envelope.eps, obj=env_obj)
        data = _extract(sol, envelope.eps)
        polish = False
    else:
        # stage 1: regularised at eps = eps_coef * h (mesh-scaled -> chatter
        # suppression that does not weaken as the mesh refines).
        eps1 = eps_coef * h
        sol = _run(eps1)
        data = _extract(sol, eps1)
    if polish:
        # stage 2: REDUCE eps (continuation), not to zero. At eps=0 the singular arc
        # is degenerate and IPOPT stalls on the real circuit; a smaller mesh-scaled
        # eps cuts the switch-location bias while staying well-posed. Warm-started
        # from stage 1; if it fails to converge, keep the stage-1 solution rather
        # than crashing the caller.
        for var in (V, E, T, Pk, FxS, Pkm, FxmS):
            opti.set_initial(var, sol.value(var))
        try:
            sol2 = _run(eps1 / polish_ratio)
            data = _extract(sol2, eps1 / polish_ratio)
        except RuntimeError:
            pass   # stage-1 data stands

    vS, ES, tS, pkS, fxS = data["v"], data["E"], data["t"], data["p_k"], data["f_x"]
    shadow = data["shadow"]
    piceS = np.interp(vS, v_grid, pice_max_grid)   # ICE pinned at the ceiling

    inv = 1.0 / vS
    dep = float(np.sum(0.5 * (np.maximum(pkS[1:], 0) * inv[1:]
                              + np.maximum(pkS[:-1], 0) * inv[:-1]) * h) / 1000.0)
    har = float(np.sum(0.5 * (np.maximum(-pkS[1:], 0) * inv[1:]
                              + np.maximum(-pkS[:-1], 0) * inv[:-1]) * h) / 1000.0)
    # switching penalty R on the node/midpoint sequence (same order as _reg) and
    # the regularised lap time it budgets
    pkmS = data["p_km"]
    seq = np.empty(2 * N + 1)
    seq[0:2 * N:2] = pkS[:N]
    seq[1:2 * N:2] = pkmS
    seq[2 * N] = pkS[N]
    reg_val = float(np.sum((np.diff(seq) / PK_REF_KW) ** 2))
    phi_exact = float("nan")
    if envelope is not None:
        phi_exact = float(np.max(vS[np.unique(np.asarray(envelope.nodes, int))]))
    return CollocationResult(
        s=s, v=vS, E=ES, t=tS, p_k=pkS, p_ice=piceS, f_x=fxS,
        lap_time_s=float(tS[-1]), deploy_mj=dep, harvest_mj=har,
        e_drawdown_mj=float(ES[0] - ES.min()), recharge_cap_mj=float(recharge_cap_mj),
        eps_final=data["eps_final"], iters=data["iters"],
        success=data["success"], recharge_shadow_s_per_mj=shadow,
        p_km=pkmS, f_xm=data["f_xm"], reg_penalty=reg_val,
        j_reg=float(tS[-1]) + data["eps_final"] * reg_val,
        phi_exact_ms=phi_exact, budget_dual=data["budget_dual"],
        envelope_sense=None if envelope is None else envelope.sense,
        return_status=data["return_status"], constr_viol=data["constr_viol"],
        inf_du=data["inf_du"])


def max_violation(g, lbg, ubg):
    """Largest violation of lbg <= g <= ubg over all constraints (0 when feasible),
    unscaled; infinite bounds never count. Used for CollocationResult.constr_viol."""
    g, lbg, ubg = (np.asarray(x, float).ravel() for x in (g, lbg, ubg))
    return float(np.max(np.concatenate((g - ubg, lbg - g, [0.0]))))


def _softplus(x, beta=1.5):
    """Smooth max(x,0): (1/beta) log(1+exp(beta x)); beta in kW^-1. Used for the
    recharge integrand so int max(-P_k,0) is differentiable. beta=1.5 keeps the
    worst exp argument (|x| <= C5.2.7 cap: 350 kW R26 / 375 kW R27 -> 525 / 562.5,
    both under the ~709.8 double-precision exp limit) finite while holding
    the residual at x=0 to (log2)/beta ~ 0.46 kW -> ~0.04 MJ of over-counted harvest
    per lap: a small CONSERVATIVE bias on the C5.2.10 cap (under-states allowed
    harvest), which is the safe side for a legal bound. Disclosed knob (Rule 24).
    The reported deploy/harvest energies use the exact max(), not this."""
    return (1.0 / beta) * ca.log1p(ca.exp(beta * x))


def _node_rhs(v, pk, fx, m, m_eff, q_d, q_l, c_rr, g, theta_k):
    """[dv/ds, dE/ds, dt/ds] at one node (theta_k a float)."""
    N = m * g * ca.cos(theta_k) + q_l * v * v
    fres = q_d * v * v + c_rr * N + m * g * ca.sin(theta_k)
    dv = (fx - fres) / (m_eff * v)
    de = -pk / (1000.0 * v)
    dt = 1.0 / v
    return ca.vertcat(dv, de, dt)