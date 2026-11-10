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
    C2' abs DC cap      -350 <= P_k <= 350             C5.2.7  (R26)
    C3  powertrain      F_x <= eta_dt*(P_ice + eff_corr*P_k*1e3)/v   powertrain
    C5  grip circle     F_x^2 + (m v^2 |kappa|)^2 <= (mu N)^2   grip (squared form)
    C6  SoC window      0 <= E <= soc_window            C5.2.9 (4 MJ R26) as box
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

ERS_ABS_CAP_KW = 350.0        # C5.2.7 R26 absolute DC cap (deploy and harvest)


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


def _interp(name, v_grid, y_grid, kind="bspline"):
    """CasADi interpolant y(v). 'bspline' (smooth C2) for genuinely smooth caps;
    'linear' for piecewise-linear regulation caps (e.g. the C5.2.8 deploy curve),
    where a spline would round the kink and overshoot the legal value."""
    return ca.interpolant(name, kind, [np.asarray(v_grid, float)],
                          np.asarray(y_grid, float))


def _f_res(m, v, theta, q_d, q_l, c_rr, g):
    """resistive_force mirror (eom.resistive_force): q_d v^2 + c_rr N + m g sin."""
    N = m * g * ca.cos(theta) + q_l * v * v          # grip.normal_load
    return q_d * v * v + c_rr * N + m * g * ca.sin(theta)


def _grip_sq_margin(m, v, kappa, theta, mu, q_l, g, f_x):
    """(mu N)^2 - F_y^2 - F_x^2  >= 0  is the friction circle (grip.max_long_force
    squared form). F_y = m v^2 |kappa|; |kappa| enters only squared so sign is
    irrelevant: F_y^2 = (m v^2)^2 kappa^2."""
    N = m * g * ca.cos(theta) + q_l * v * v
    fy_sq = (m * v * v) ** 2 * kappa ** 2
    return (mu * N) ** 2 - fy_sq - f_x ** 2


def _drive_force(v, p_ice_w, p_k_kw, eta_dt, eff_corr):
    """powertrain.drive_force mirror: eta_dt (P_ice + eff_corr P_k_dc*1e3) / v."""
    return eta_dt * (p_ice_w + eff_corr * p_k_kw * 1.0e3) / v


def solve_collocation(
    s, kappa, theta, m, mu, q_l, q_d, *,
    v_grid, pice_max_grid, deploy_cap_grid,
    v_warm, pk_warm,
    recharge_cap_mj, soc_window_mj=4.0, e_start=None,
    eta_dt=0.95, eff_corr=0.97, c_rr=C_RR_DEFAULT, g=G_STD, gamma=0.0,
    v_floor=5.0, eps_coef=0.3, polish=True,
    fixed_pk=None, max_iter=3000, tol=1e-7, verbose=False,
):
    """Solve the Gate-1 optimal-lap OCP. s, kappa, theta: node arrays (SI, theta
    rad), s[0]=0, uniform, NON-wrapped (node N at s=L). v_warm, pk_warm: three-pass
    warm-start on the same nodes (m/s, kW). v_grid/pice_max_grid/deploy_cap_grid:
    tabulated caps (m/s; W; kW) for the interpolants. recharge_cap_mj: C5.2.10 cap.
    e_start defaults to a full store (soc_window_mj).

    fixed_pk (optional): if given, P_k is pinned to this node array instead of
    being free -- the VALIDATION leg (reproduce the three-pass under its own fixed
    deploy). Returns CollocationResult. Raises RuntimeError on solver failure.
    """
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

    opti = ca.Opti()
    V = opti.variable(N + 1)
    E = opti.variable(N + 1)
    T = opti.variable(N + 1)
    Pk = opti.variable(N + 1)
    Pice = opti.variable(N + 1)
    Fx = opti.variable(N + 1)
    # midpoint controls (Hermite-Simpson separated)
    Pkm = opti.variable(N)
    Picem = opti.variable(N)
    Fxm = opti.variable(N)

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
        # C8 ICE ceiling
        opti.subject_to(Pice[k] >= 0)
        opti.subject_to(Pice[k] <= pice_max(vk))
        # C2 deploy cap (C5.2.8 inactive) + C2' abs DC cap both sides (C5.2.7).
        # The explicit +ERS cap also clamps any b-spline overshoot at the curve's
        # 350-kW kink, so P_k stays provably legal.
        opti.subject_to(Pk[k] <= deploy_cap(vk))
        opti.subject_to(opti.bounded(-ERS_ABS_CAP_KW, Pk[k], ERS_ABS_CAP_KW))
        # C3 powertrain ceiling on the tractive force
        opti.subject_to(Fx[k] <= _drive_force(vk, Pice[k], Pk[k], eta_dt, eff_corr))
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
        opti.subject_to(Picem[k] >= 0)
        opti.subject_to(Picem[k] <= pice_max(vm))
        opti.subject_to(Pkm[k] <= deploy_cap(vm))
        opti.subject_to(opti.bounded(-ERS_ABS_CAP_KW, Pkm[k], ERS_ABS_CAP_KW))
        opti.subject_to(Fxm[k] <= _drive_force(vm, Picem[k], Pkm[k], eta_dt,
                                               eff_corr))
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
    opti.set_initial(V, vw)
    opti.set_initial(Pk, pw)
    opti.set_initial(Fx, 0.0)
    opti.set_initial(Pice, np.interp(vw, v_grid, pice_max_grid))
    # E warm: integrate the warm deploy as a drawdown from full (dE = -P_k/(1000 v)
    # ds, deploy only in the guess), clipped to the window -- a feasible-ish E path
    # so IPOPT does not repair every energy defect from a flat start.
    de = -np.maximum(pw, 0.0) / (1000.0 * vw) * h
    e_guess = np.clip(e_start + np.concatenate([[0.0], np.cumsum(de[:-1])]),
                      0.0, soc_window_mj)
    opti.set_initial(E, e_guess)
    opti.set_initial(T, np.cumsum(np.full(N + 1, h)) / np.mean(vw))

    def _run(eps):
        Jtot = J
        if eps > 0:
            seq = []
            for k in range(N):
                seq.append(Pk[k]); seq.append(Pkm[k])
            seq.append(Pk[N])
            # normalise the jump by the DC cap so the penalty is O(1) per switch
            # (not O(350^2) in kW) -- otherwise it swamps the ~90 s lap objective on
            # a many-corner circuit and destabilises IPOPT's restoration phase.
            reg = sum(((seq[i + 1] - seq[i]) / ERS_ABS_CAP_KW) ** 2
                      for i in range(len(seq) - 1))
            Jtot = J + eps * reg
        opti.minimize(Jtot)
        opti.solver("ipopt", {"print_time": False},
                    {"print_level": 5 if verbose else 0, "max_iter": max_iter,
                     "tol": tol, "mu_strategy": "adaptive"})
        return opti.solve()

    eps1 = eps_coef * h
    sol = _run(eps1)
    if polish:
        # warm-start stage 2 from stage 1 primal, eps -> 0
        for var in (V, E, T, Pk, Pice, Fx, Pkm, Picem, Fxm):
            opti.set_initial(var, sol.value(var))
        sol = _run(0.0)
        eps_final = 0.0
    else:
        eps_final = eps1

    # recharge-cap shadow price: -dT/d(R_cap). opti.dual of a (g <= 0) constraint
    # in a minimisation is >= 0; relaxing the cap (more harvest) lowers T, so the
    # marginal value of a MJ of allowance is that multiplier. ~0 when the cap is
    # slack. Reported as a magnitude in s/MJ.
    if recharge_con is not None:
        try:
            shadow = abs(float(sol.value(opti.dual(recharge_con))))
        except Exception:
            shadow = float("nan")
    else:
        shadow = float("nan")

    vS = np.atleast_1d(sol.value(V)).ravel()
    ES = np.atleast_1d(sol.value(E)).ravel()
    tS = np.atleast_1d(sol.value(T)).ravel()
    pkS = np.atleast_1d(sol.value(Pk)).ravel()
    piceS = np.atleast_1d(sol.value(Pice)).ravel()
    fxS = np.atleast_1d(sol.value(Fx)).ravel()
    stats = sol.stats()

    inv = 1.0 / vS
    dep = float(np.sum(0.5 * (np.maximum(pkS[1:], 0) * inv[1:]
                              + np.maximum(pkS[:-1], 0) * inv[:-1]) * h) / 1000.0)
    har = float(np.sum(0.5 * (np.maximum(-pkS[1:], 0) * inv[1:]
                              + np.maximum(-pkS[:-1], 0) * inv[:-1]) * h) / 1000.0)
    return CollocationResult(
        s=s, v=vS, E=ES, t=tS, p_k=pkS, p_ice=piceS, f_x=fxS,
        lap_time_s=float(tS[-1]), deploy_mj=dep, harvest_mj=har,
        e_drawdown_mj=float(ES[0] - ES.min()), recharge_cap_mj=float(recharge_cap_mj),
        eps_final=eps_final, iters=int(stats.get("iter_count", -1)),
        success=bool(stats.get("success", False)),
        recharge_shadow_s_per_mj=shadow)


def _softplus(x, beta=1.5):
    """Smooth max(x,0): (1/beta) log(1+exp(beta x)); beta in kW^-1. Used for the
    recharge integrand so int max(-P_k,0) is differentiable. beta=1.5 keeps the
    worst exp argument (|x|<=350 kW) under the double-precision limit while holding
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