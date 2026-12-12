"""Gate 1 step 5: free-optimal MGU-K deploy via direct collocation (2026 Suzuka Q).

Reuses the three-pass driver's world-build VERBATIM (import from plot_gate1_qss), builds
the true speed-dependent regulation caps from the fitted gears + loaded rulebook,
then solves the minimum-lap-time OCP (physics/collocation.py) with the deploy power
free -- the Pontryagin optimum the three-pass only reported against. The recharge
cap is swept {8.5, 4} MJ (C5.2.10 a / the DOC-034 floor ii, not public -> swept,
Rule 8/22). Draws (Rule 14):

  Figure A (validation) : optimal v(s) over the three-pass and the measured trace
                          (flatline-guarded).
  Figure B (engineering): optimal deploy P_k(s) with the full-deploy (bang) vs
                          interior (singular) arcs, and the ES charge E(s) ledger.

This is the lap the stress-tester runs for the D-A/D-B/D-C/D-D deliverables.

Run:  .venv\\Scripts\\python scripts\\collocate_gate1.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.physics import collocation as co
from stresstest.physics import powertrain as pt
from stresstest.physics import qss
from stresstest.physics.gearsel import engine_speed_geared
from stresstest.physics.mass import min_mass
from stresstest.rulebook.loader import load_rulebook
from stresstest.rulebook.session import quali_deploy_curve
from stresstest.world.align import align_car_data
from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy

# reuse the EXACT validated world-build / grip / gears / resample from the
# three-pass driver (same directory; its heavy work is guarded under __main__).
from plot_gate1_qss import (DS_MESH, ETA_TH, Q_D_PROVISIONAL, RULE_VERSION,
                            SESSION, YEAR, COUNTRY, build_gears, build_world,
                            fit_grip, held_value_mask, make_closures, resample)

HERE = Path(__file__).resolve().parent

# --- collocation mesh: coarser than the ds=2 three-pass for a fast first solve.
# Drop to 2.0 for the production lap once convergence is confirmed; 10.0 is a
# smoke-test. (Exposed knob, Rule 24.)
DS_COLLO = 10.0            # coarse for a fast first real run; drop to 2-4 for
                           # production once convergence is confirmed (Rule 24)
RUN_VALIDATION_LEG = False  # the synthetic de-risk already validated the transcription
                           # (-0.66%); the fixed-deploy leg is a bonus, off by default
# C5.2.10 recharge caps are SWEPT, not chosen: which per-event value applies is a
# B7.2.1 b document figure (A6/D8, not public). The sweep is defined by rulebook KEYS
# so every value comes from the loaded rule version (Rule 23): the base limit (a)
# and the quali floor (ii). Values: energy_rules(rb).
RECHARGE_SWEEP_KEYS = ("base", "quali_floor_ii")
# Session -> C5.2.8 deploy curve: one source, stresstest.rulebook.session
# (R26 quali = overtake_active, C5.2.8 ii, A2 withdrawn; R27 quali = power_limited_quali over the
# whole lap, decision 25a). An unknown C5.2.8 structure raises there.
# The a-priori bands below were registered for R26 only; other versions print n/a.
APRIORI_VERSION = "R26"
MGUK_TORQUE_MAX_NM = 500.0          # C5.2.11 REG (R26/R27 identical); mech torque,
                                    # crank-referenced. Not in the rulebook YAML
                                    # (candidate to move in; cf. eff_corr note).
V_GRID_HI = 100.0                   # m/s; above the Suzuka top speed (~89 m/s)
V_GRID_LO, V_GRID_N = 5.0, 400       # the committed grid: 400 points, 5 -> 100 m/s
V_GRID_STEP = (V_GRID_HI - V_GRID_LO) / (V_GRID_N - 1)    # 0.2381 m/s, held
# Decision 36: headroom below the grid top. Above the last grid point the CasADi
# interpolants extrapolate instead of refusing, so a lap must stay at least this far
# below v_grid_hi (covers the ICE b-spline end segment and the QSS step bias; the QSS
# lap is already an upper bound on every solved lap). DERIVED knob, disclosed.
GRID_MARGIN_MS = 1.0                # m/s (3.6 km/h); about 4 grid steps

# a-priori (Rule 13/25): pre-registered BEFORE the run.
LAP_BAND_S = (92.1, 93.3)           # optimal lap: slower than the three-pass once
                                    # 21.84 -> ~12.5 MJ legal energy clips
SHADOW_BAND = (0.1, 0.5)            # s/MJ: marginal lap-time value of recharge
BUDGET_BINDS = True                 # the cap should bind on the real lap


def energy_rules(rb, circuit=None):
    """The rule-version-dependent energy values the step-5 layer needs, read from
    the loaded rulebook (Rule 23; values verified against the TR extracts):
      ers_cap        [kW] C5.2.7  absolute ERS-K DC power (R26 350, R27 375)
      soc_window     [MJ] C5.2.9  ES state-of-charge window (R26 4.0, R27 4.5)
      recharge_caps  [MJ] C5.2.10 swept caps, in RECHARGE_SWEEP_KEYS order
    circuit (key, optional; decision 79 (a')): None, or a circuit whose registry
    recharge_caps_mj is None, gives the key sweep above unchanged. A circuit with its
    own caps gets those, each checked inside [quali_floor_ii, base] of the loaded
    rulebook (the range C5.2.10 i / ii can set for Qualifying), and a circuit with
    rule_versions refuses any other version. Both refusals raise before any solve.
    """
    rc = rb.values["C5.2.10"].value
    caps = tuple(float(rc[k]) for k in RECHARGE_SWEEP_KEYS)
    if circuit is not None:
        from stresstest.world.circuits import get_circuit
        circ = get_circuit(circuit)
        if circ.rule_versions is not None and rb.name not in circ.rule_versions:
            raise ValueError(f"{circ.name}: rule version {rb.name} not allowed "
                             f"(registry rule_versions {circ.rule_versions})")
        if circ.recharge_caps_mj is not None:
            lo, hi = float(rc["quali_floor_ii"]), float(rc["base"])
            caps = tuple(float(c) for c in circ.recharge_caps_mj)
            bad = [c for c in caps if not lo <= c <= hi]
            if not caps or bad:
                raise ValueError(f"{circ.name}: recharge caps {caps} MJ outside the "
                                 f"C5.2.10 range [{lo:g}, {hi:g}] of {rb.name}")
    return dict(ers_cap=float(rb.values["C5.2.7"].value),
                soc_window=float(rb.values["C5.2.9"].value),
                recharge_caps=caps,
                version=rb.name)


def cap_grid(v_grid_hi=V_GRID_HI):
    """Speed grid of the cap tables. v_grid_hi = V_GRID_HI gives the committed grid
    exactly (linspace(5, 100, 400)); a higher limit (decision 29h: Monza 120 m/s, the
    R27 three-pass top speed 406.7 km/h + 6 %) keeps the SAME STEP, so every grid
    point below 100 m/s is unchanged."""
    n = int(round((v_grid_hi - V_GRID_LO) / V_GRID_STEP)) + 1
    if not np.isclose((v_grid_hi - V_GRID_LO) / (n - 1), V_GRID_STEP, rtol=1e-9):
        raise ValueError(f"v_grid_hi {v_grid_hi} is not on the {V_GRID_STEP:.6f} m/s step")
    return np.linspace(V_GRID_LO, v_grid_hi, n)


def grid_headroom_ok(v_peak, v_grid_hi, margin=GRID_MARGIN_MS):
    """Decision 36: True when a lap's peak speed [m/s] sits at least `margin` below
    the cap-table grid top, i.e. every cap the lap uses is interpolated, never
    extrapolated. Shared by the G0 preflight (on the QSS peak) and the after-solve
    guard (mesh_convergence.check_grid, on every solved lap)."""
    return bool(float(v_peak) <= float(v_grid_hi) - float(margin))


def build_cap_tables(rb, sched, eff_corr=pt.EFF_CORR_C5_2_21, v_grid_hi=V_GRID_HI):
    """Speed-dependent regulation caps for the collocation interpolants, from the
    loaded rulebook + fitted gears (so the solver stays rulebook-free, Rule 23).

    P_ice,max(v) [W] : ICE at the C5.2.3/4 fuel-flow ceiling, through the gearing
                       N = engine_speed_geared(sched, v).
    deploy_cap(v)[kW]: C5.2.8 quali curve (rulebook.session), clipped by the C5.2.7 cap.
    tq_dep(v), tq_har(v) [kW]: DC-power equivalents of the C5.2.11 500 Nm mechanical
                       torque cap, referenced to crankshaft speed (C5.18.2: MGU-K
                       fixed-ratio to the crank, so shaft speed = N). omega = 2 pi N
                       / 60. The C5.2.21 correction is applied in the appropriate
                       direction each way (DERIVED):
                         deploy  (DC->mech):  tau = eff_corr * P_dc / omega
                                 => P_dc,max = tau_max * omega / eff_corr
                         harvest (mech->DC):  tau = P_dc / (eff_corr * omega)
                                 => |P_dc|max = tau_max * omega * eff_corr
                       so the DC caps are asymmetric: deploy slightly looser,
                       harvest slightly tighter. Both sawtooth down at each upshift
                       (N drops), so the kernel interpolates them LINEARLY.
    """
    fuel_curve = rb.values["C5.2.4"].value
    fuel_ceil = rb.values["C5.2.3"].value["fuel_energy_flow_max"]
    deploy_curve = quali_deploy_curve(rb)
    ers_cap = rb.values["C5.2.7"].value
    v_grid = cap_grid(v_grid_hi)
    pice = np.array([float(pt.ice_power(engine_speed_geared(sched, v)[1],
                                        fuel_curve, fuel_ceil, eta_th=ETA_TH))
                     for v in v_grid])
    dep = np.array([float(pt.mguk_deploy_dc(3.6 * v, deploy_curve, ers_cap))
                    for v in v_grid])
    # C5.2.11 torque caps. engine_speed_geared vectorises -> N[rpm] on the grid.
    _, N = engine_speed_geared(sched, v_grid)
    omega = 2.0 * np.pi * N / 60.0                       # crank/MGU-K shaft rad/s
    tq_dep = MGUK_TORQUE_MAX_NM * omega / eff_corr / 1.0e3      # kW
    tq_har = MGUK_TORQUE_MAX_NM * omega * eff_corr / 1.0e3      # kW magnitude
    # Clip at the C5.2.7 absolute cap. Legally identical (the kernel already
    # enforces |P_k| <= ers_cap, so P_k <= tq AND P_k <= cap == P_k <= min(tq, cap)),
    # but numerically essential: unclipped, the tables sawtooth at every upshift
    # (~400 kW per (m/s) across one grid cell). Those constraints are inactive there,
    # yet an interior-point method still adds (mu/slack)*grad from every inequality,
    # so the discontinuous gradients stall the barrier subproblem (real lap: mu frozen
    # at 10^-1.5, 5000 iterations; hairpin synthetic: 2725 vs 20 iterations clipped,
    # identical lap). Every gear above 1st sits above the cap, so clipping removes
    # all sawtooth teeth, leaving one gentle kink at the 1st-gear crossover.
    tq_dep = np.minimum(tq_dep, ers_cap)
    tq_har = np.minimum(tq_har, ers_cap)
    return v_grid, pice, dep, tq_dep, tq_har


def collo_world(world, ds):
    """World (kappa, theta) sampled on the collocation mesh s_c = 0..L (N+1 nodes,
    non-wrapped; node N at s=L). periodic interp from the raw world arrays."""
    L = world["lap_length"]
    N = max(2, int(round(L / ds)))
    s_c = np.linspace(0.0, L, N + 1)
    kappa_c = np.interp(s_c, world["s_raw"], world["kappa_on_raw"], period=L)
    theta_c = np.interp(s_c, world["s_raw"], world["theta_raw"], period=L)
    return s_c, kappa_c, theta_c, L


def judge(tag, r, t_three_pass, v_grid, tq_dep, tq_har, ers_cap, version):
    """A-priori judgement line for a free-optimal solve (Rule 13/17/21)."""
    if version != APRIORI_VERSION:
        print(f"-- {tag} [{version}] -- a-priori bands registered for "
              f"{APRIORI_VERSION} only: WITHIN/OUTSIDE below is n/a")
    lo, hi = LAP_BAND_S
    slo, shi = SHADOW_BAND
    in_band = lo <= r.lap_time_s <= hi
    sh = r.recharge_shadow_s_per_mj
    binds = np.isfinite(sh) and sh > 1e-4
    # comparability: only solves that finished at the nominal polish eps can be
    # compared with each other (a fallback/failed-polish eps biases the switching and
    # can leave the recharge cap slack -- seen with C4 sawtooth tables, harvest 6.92
    # of 8.5 MJ). Nominal = kernel defaults eps_coef 0.3, polish_ratio 10, on the
    # ACTUAL mesh spacing h = L/N (not DS_COLLO: round(L/ds) makes h = 10.0035 m at
    # Suzuka, enough to fail isclose against 0.3*DS_COLLO/10).
    eps_nominal = 0.3 * float(r.s[1] - r.s[0]) / 10.0
    comparable = bool(np.isclose(r.eps_final, eps_nominal))
    # C4 binding (Rule 12): nodes sitting on a torque cap where it is below ers_cap
    tqd = np.interp(r.v, v_grid, tq_dep)
    tqh = np.interp(r.v, v_grid, tq_har)
    n_dep = int(np.sum((tqd < ers_cap - 1.0) & (r.p_k >= tqd - 1.0)))
    n_har = int(np.sum((tqh < ers_cap - 1.0) & (r.p_k <= -tqh + 1.0)))
    worst = float(max(np.max(r.p_k - tqd), np.max(-r.p_k - tqh)))
    print(f"-- {tag} [{version}] --")
    print(f"  success={r.success}  iters={r.iters}  eps_final={r.eps_final:.1e}  "
          f"{'COMPARABLE' if comparable else 'NOT COMPARABLE (eps != nominal)'}")
    print(f"  C4 binding nodes: deploy {n_dep}  harvest {n_har}   v_min "
          f"{r.v.min():.1f} m/s ({3.6*r.v.min():.0f} km/h)   worst torque-cap "
          f"overshoot {worst:+.2f} kW")
    print(f"  lap = {r.lap_time_s:.3f} s   (a-priori {lo}-{hi} s)  "
          f"{'WITHIN' if in_band else 'OUTSIDE'}   "
          f"vs three-pass {t_three_pass:.3f} s ({(r.lap_time_s-t_three_pass):+.3f} s)")
    print(f"  deploy {r.deploy_mj:.2f} MJ   harvest {r.harvest_mj:.2f} MJ   "
          f"store drawdown {r.e_drawdown_mj:.2f} MJ   E(L) {r.E[-1]:.2f} MJ")
    print(f"  recharge shadow price = {sh:.3f} s/MJ   (a-priori {slo}-{shi}; "
          f"cap {'BINDS' if binds else 'slack'}; a-priori binds={BUDGET_BINDS})")


def make_figures(s_c, r, res, v_meas_u, span, v_grid, dep_grid, grip, rcap,
                 soc_window_mj, version):
    s_km = s_c / 1000.0
    s_three_km = res.s / 1000.0

    # Figure A: validation overlay
    figA, (axv, axr) = plt.subplots(2, 1, figsize=(13, 7), sharex=True,
                                    gridspec_kw={"height_ratios": [3, 1]})
    if span is not None:
        for ax in (axv, axr):
            ax.axvspan(span[0] / 1000, span[1] / 1000, color="0.88")
    axv.plot(s_three_km, v_meas_u * 3.6, color="0.45", lw=1.4, label="measured")
    axv.plot(s_three_km, res.v * 3.6, color="tab:blue", lw=1.0, alpha=0.8,
             label="three-pass (fixed policy)")
    axv.plot(s_km, r.v * 3.6, color="tab:red", lw=1.4, label="collocation (optimal)")
    axv.set_ylabel("speed [km/h]")
    axv.set_title(f"Gate 1 step 5: optimal lap vs three-pass vs measured "
                  f"(R_cap={rcap} MJ, mu={grip.mu:.2f}, {version})")
    axv.legend(loc="lower right"); axv.grid(True, alpha=0.3)
    # residual: optimal - three-pass (resampled onto s_c)
    v_tp_on_c = np.interp(s_c, res.s, res.v, period=res.lap_length)
    axr.axhline(0, color="0.5", lw=0.8)
    axr.plot(s_km, (r.v - v_tp_on_c) * 3.6, color="tab:purple", lw=1.0)
    axr.set_ylabel("opt-3pass [km/h]"); axr.set_xlabel("arc length s [km]")
    axr.grid(True, alpha=0.3)
    figA.tight_layout()
    outA = HERE / "collocate_gate1_validation.png"
    figA.savefig(outA, dpi=130)

    # Figure B: deploy policy (bang vs singular) + energy ledger
    figB, axp = plt.subplots(figsize=(13, 5.5))
    cap_on_c = np.interp(r.v, v_grid, dep_grid)
    at_cap = r.p_k >= cap_on_c - 1.0                 # full deploy (bang)
    at_zero = np.abs(r.p_k) <= 1.0
    singular = (~at_cap) & (~at_zero) & (r.p_k > 0)  # interior deploy (singular arc)
    axp.plot(s_km, r.p_k, color="tab:red", lw=1.0, label="deploy P_k [kW]")
    ymin = min(-360, r.p_k.min() * 1.05)
    axp.fill_between(s_km, ymin, 360, where=at_cap, color="tab:green", alpha=0.12,
                     step="mid", label="full deploy (bang)")
    axp.fill_between(s_km, ymin, 360, where=singular, color="tab:orange", alpha=0.15,
                     step="mid", label="interior (singular arc)")
    axp.axhline(0, color="0.6", lw=0.6)
    axp.set_ylim(ymin, 380)
    axp.set_xlabel("arc length s [km]"); axp.set_ylabel("MGU-K DC power [kW]")
    axp.set_title(f"Gate 1 step 5: optimal deploy structure + ES ledger "
                  f"(R_cap={rcap} MJ, {version})")
    axp.legend(loc="upper left", fontsize=8, ncol=2)
    axp.grid(True, alpha=0.3)
    axe = axp.twinx()
    axe.plot(s_km, r.E, color="tab:blue", lw=1.2, label="E(s) [MJ]")
    axe.axhline(soc_window_mj, color="tab:blue", ls=":", lw=0.8)
    axe.set_ylabel("ES charge E [MJ]", color="tab:blue")
    axe.set_ylim(-0.1, soc_window_mj + 0.3)
    axe.tick_params(axis="y", labelcolor="tab:blue")
    figB.tight_layout()
    outB = HERE / "collocate_gate1_engineering.png"
    figB.savefig(outB, dpi=130)
    print(f"wrote {outA.name} and {outB.name} into scripts/")


def main():
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    car = load_car_data(YEAR, COUNTRY, SESSION)
    rb = load_rulebook(RULE_VERSION)

    m = min_mass("qualifying")
    world = build_world(trace)
    aligned = align_car_data(trace, car)
    bad = held_value_mask(aligned.speed)
    grip = fit_grip(world, aligned, m)
    sched, shift_rpm = build_gears(car, trace)
    drive_force_at, deploy_dc_at = make_closures(rb, sched)

    # three-pass: warm-start + validation reference
    s_u, kappa_u, theta_u, v_meas_u, span = resample(world, aligned, bad, DS_MESH)
    res = qss.solve_qss(s_u, kappa_u, theta_u, m, grip.mu, grip.q_l,
                        Q_D_PROVISIONAL, drive_force_at, deploy_dc_at,
                        lap_length=world["lap_length"])
    print(f"=== three-pass reference: lap {res.lap_time_s:.3f} s "
          f"(mu={grip.mu:.3f}, q_l={grip.q_l:.3f}, N_lim={shift_rpm:.0f}) ===")

    rules = energy_rules(rb)
    cap = rules["ers_cap"]
    print(f"=== rules {rules['version']}: C5.2.7 {cap:.0f} kW, C5.2.9 "
          f"{rules['soc_window']} MJ, C5.2.10 sweep {rules['recharge_caps']} MJ ===")
    v_grid, pice_grid, dep_grid, tq_dep_grid, tq_har_grid = build_cap_tables(rb, sched)
    # C4 bite report (a-priori, Rule 13): where does the torque cap fall below the
    # C5.2.7 DC cap? That is the only region where C5.2.11 can change the optimum.
    tl = tq_dep_grid < cap
    if tl.any():
        print(f"=== C5.2.11 torque cap: deploy torque-limited (<{cap:.0f} "
              f"kW DC) up to {v_grid[tl].max():.1f} m/s ({3.6*v_grid[tl].max():.0f} "
              f"km/h); above that the {cap:.0f} kW cap binds and C4 is slack ===")
    else:
        print(f"=== C5.2.11 torque cap slack everywhere on the grid (N high enough "
              f"that {cap:.0f} kW always binds first) ===")
    s_c, kappa_c, theta_c, L = collo_world(world, DS_COLLO)
    v_warm = np.interp(s_c, res.s, res.v, period=L)
    pk_warm = np.interp(s_c, res.s, res.deploy_kw, period=L)
    print(f"=== collocation mesh: ds={DS_COLLO} m, {len(s_c)} nodes ===")

    # warm-start grip feasibility: the three-pass sits on the lateral ceiling at
    # apexes; interpolation onto this mesh can nudge a node over the circle, which
    # would start IPOPT infeasible. Report it (a few is fine -- the solver lowers v;
    # many means the mesh is too coarse through the corners).
    Nl = m * 9.81 * np.cos(theta_c) + grip.q_l * v_warm ** 2
    Fy = m * v_warm ** 2 * np.abs(kappa_c)
    n_bad = int(np.sum(Fy > grip.mu * Nl + 1.0))
    if n_bad:
        print(f"   note: {n_bad}/{len(s_c)} warm-start nodes slightly over the grip "
              f"circle (solver will pull v down; coarsen-check if it stalls)")

    common = dict(v_grid=v_grid, pice_max_grid=pice_grid, deploy_cap_grid=dep_grid,
                  torque_cap_dep_grid=tq_dep_grid, torque_cap_har_grid=tq_har_grid,
                  v_warm=v_warm, pk_warm=pk_warm, ers_abs_cap_kw=cap,
                  soc_window_mj=rules["soc_window"],
                  q_d=Q_D_PROVISIONAL, verbose=True)   # verbose -> IPOPT iteration table

    # --- the deliverable: free-optimal lap, recharge swept. Run FIRST so a hiccup
    # in the optional validation leg can never cost the real result. ---
    base = None
    for rcap in rules["recharge_caps"]:
        try:
            r = co.solve_collocation(s_c, kappa_c, theta_c, m, grip.mu, grip.q_l,
                                     recharge_cap_mj=rcap, polish=True,
                                     max_iter=5000, **common)
        except RuntimeError:
            # safety net: one retry with 3x stronger singular-arc regularisation
            # (disclosed in the judge line via eps_final; Rule 24)
            print(f"!! R_cap={rcap}: first solve failed -> retrying with eps_coef=0.9")
            try:
                r = co.solve_collocation(s_c, kappa_c, theta_c, m, grip.mu,
                                         grip.q_l, recharge_cap_mj=rcap,
                                         polish=True, max_iter=5000,
                                         eps_coef=0.9, **common)
            except RuntimeError:
                print(f"!! R_cap={rcap}: retry also failed -- skipping this cap")
                continue
        judge(f"free-optimal, R_cap={rcap} MJ", r, res.lap_time_s, v_grid,
              tq_dep_grid, tq_har_grid, cap, rules["version"])
        if base is None:
            base = (rcap, r)

    if base is None:
        print("!! no free-optimal solve converged -- paste the IPOPT output above")
        return
    rcap0, r0 = base
    make_figures(s_c, r0, res, v_meas_u, span, v_grid, dep_grid, grip, rcap0,
                 rules["soc_window"], rules["version"])

    # --- optional consistency check: fixed-deploy collocation vs three-pass. The
    # synthetic de-risk already validated the transcription (-0.66%), so this is a
    # bonus and NON-FATAL -- a stall here never blocks the deliverable above. ---
    if RUN_VALIDATION_LEG:
        try:
            val = co.solve_collocation(s_c, kappa_c, theta_c, m, grip.mu, grip.q_l,
                                       recharge_cap_mj=50.0, fixed_pk=pk_warm,
                                       polish=False, max_iter=5000, **common)
            dlap = (val.lap_time_s - res.lap_time_s) / res.lap_time_s * 100
            print(f"-- validation leg (fixed deploy) -- lap {val.lap_time_s:.3f} s "
                  f"vs three-pass {res.lap_time_s:.3f} s ({dlap:+.2f}%)  "
                  f"{'OK' if abs(dlap) < 2.0 else 'CHECK'}")
        except RuntimeError:
            print("-- validation leg did not converge (non-fatal; the free-optimal "
                  "results above stand) --")


if __name__ == "__main__":
    main()