"""G0 grid pre-flight (v20 Step 4, decision 36 (a)): does every solve stay on the
cap-table speed grid? No collocation solves.

Why. The collocation kernel reads its speed-dependent caps (ICE power, C5.2.8 deploy,
C5.2.11 torque) from tables on collocate_gate1.cap_grid, 5 m/s to v_grid_hi (Suzuka 100
m/s = 360 km/h; Monza 120 m/s = 432 km/h, decision 29h). Above the last grid point the
CasADi interpolants EXTRAPOLATE instead of refusing, so a lap that goes past the top
runs on caps that were never tabulated, with no warning. v20 makes this likely: R26
Qualifying now deploys to 355 km/h (C5.2.8 ii), the Suzuka fast world (q_d 0.4798) is
the lowest-drag Suzuka car yet, and the flat-cap sets (r27, r26_l_deploy, r27_a7) have
no taper at all.

Method. The QSS three-pass (physics/qss.py) with full deploy everywhere, no energy
budget and no C5.2.11 torque cap, on the same drive-force and resistance model, is an
upper bound on the speed of every solved lap at every point (the energy budget, torque
cap and midpoint grip only take speed away). So its peak bounds every solve's peak.
Per circuit: one OpenF1 world build, grip fit and gear fit (exactly as
mesh_convergence.setup), then one QSS lap per set x world. The QSS straight-line
ceiling is raised to V_CEIL_PREFLIGHT (150 m/s) here so the QSS peak is never clipped
by qss.V_CEILING_DEFAULT (120 m/s = Monza's grid top).

Sets: Suzuka = ladder_w8.SETS (all 8); Monza = ladder_w8.MZ_SETS + r27_a5 (the Step 5
Monza ladder). Worlds: world/circuits.py bracket_world, fast and slow. m = 772 kg
(min_mass("qualifying")).

REGISTERED before the run:
Checks (correctness; PASS / FAIL):
  G0  per case: QSS peak <= v_grid_hi - GRID_MARGIN_MS (1 m/s; collocate_gate1.
      grid_headroom_ok). Pass line: Suzuka 99 m/s = 356.4 km/h; Monza 119 m/s =
      428.4 km/h.
  C1  per case: QSS peak <= the terminal speed (drive force = resistance) on the
      steepest descent of the lap + C1_TOL_MS (0.1 m/s). A car cannot settle above its
      fastest equilibrium; a peak above it means the QSS or the closure is wrong.
  C2  per case: QSS peak <= qss.V_CEILING_DEFAULT - GRID_MARGIN_MS (119 m/s), so the
      three-pass warm start mesh_convergence.setup builds (default ceiling) is not
      ceiling-clipped either.
Predictions (PASS / PREDICTION MISSED, recorded). Basis: flat-road terminal speeds at
the fuel-flow ceiling (N >= 10500 rpm, eta_th 0.45).
  GP1  every r26, r26_l_fuel, r26_l_soc, r26_l_ers and r27_a5 case passes G0
  GP2  every case in both slow worlds passes G0
  GP3  Monza r26, r27, r27_a5 pass G0 in both worlds
  GP4  at least one of r27, r26_l_deploy, r27_a7 FAILS G0 in the Suzuka fast world

Failure rule (registered with the check). A circuit with any G0 FAIL takes
  v_grid_hi_new = the first grid point (same step, collocate_gate1.cap_grid) at or
                  above RAISE_FACTOR (1.06, the decision 29h headroom) x the highest
                  QSS peak over every set and world at that circuit,
for every set at that circuit (one grid per circuit, as in 29h). At Suzuka the R26
references from the noise-floor run (both worlds, 8.5 / 4 MJ, ds 6) were solved on the
100 m/s grid, so the run also does a TABLE CHECK (no solves): the old and new CasADi
interpolants, built exactly as the kernel builds them (collocation._interp, same kinds),
are compared at every node speed of those reference laps:
  T1  max |dP_ice| <= TBL_TOL_PICE_KW (0.01 kW = 10 W; b-spline, may move near the old
      grid end) and max |d deploy cap|, |d torque caps| <= TBL_TOL_LIN_KW (1e-6 kW;
      linear, unchanged below the old top by construction).
  T1 PASS -> the references stand on the new grid. T1 FAIL -> stop: they are re-solved
  or kept by a separate decision. Note: the setup stamp does not record v_grid_hi, so
  the stale-lap guard would NOT notice a grid change (open item, decided separately).

RUN RECORD (v20, 2 Dec 2026; grids Suzuka 100 / Monza 120 m/s at the run).
QSS peaks [km/h], fast / slow:
  Suzuka  r26 349.0 / 317.2   r27 368.4 / 312.7   r26_l_deploy 365.2 / 309.9
          r26_l_fuel 349.8 / 319.9   r26_l_soc 349.0 / 317.2   r27_a5 341.3 / 308.4
          r27_a7 380.5 / 323.4   r26_l_ers 349.0 / 320.7
          (fast-world peaks at s 0.52-0.59 km, the main straight into Turn 1;
          steepest descent -3.88 deg)
  Monza   r26 353.5 / 342.3   r27 406.6 / 349.8   r27_a5 347.4 / 327.8
Checks: G0 FAIL 19/22 (Suzuka fast r27, r26_l_deploy, r27_a7); C1 PASS 22/22; C2 PASS
22/22. Predictions: GP1 PASS, GP2 PASS, GP3 PASS, GP4 PASS.
Failure rule: Suzuka v_grid_hi 100 -> 112.1429 m/s (403.7 km/h, 451 points; first grid
point >= 1.06 x 380.5 km/h). T1 PASS at all four R26 Suzuka references (fast 'pert',
slow 'pert6'; 8.5 and 4 MJ): |dP_ice| <= 6.4e-12 kW, deploy and torque tables
identical -> the references stand. Monza unchanged (120 m/s; r27 fast 21.8 km/h below
the pass line). Applied in world/circuits.py (decision 36 outcome).
Decision 37 (b): the stamp RECORDS v_grid_hi (setup_stamp.stamp_v_grid_hi) and does
not check it; the grid is protected by the after-solve guard below and by T1 at each
registered grid change.
Notes for Step 5 (recorded, not checks): R26 Monza fast peaks at 353.5 km/h, on the
steep C5.2.8 ii segment (337.5 -> 355 km/h) where v19's energy-free Monza laps failed
(decision 31b); every R26-taper peak sits within 1 km/h of its flat-road terminal
speed, so those laps reach the taper equilibrium. A re-run of this script now judges
Suzuka against the 112.1429 m/s grid (pass line 400.1 km/h).

After-solve guard (decision 36 (c)): mesh_convergence.check_grid applies the same
headroom to every solved lap before it is saved (solve_one, ladder_w8 envelopes,
envelope_run, envelope_mesh_bias) and stops the run on a breach.

FIGURES
  grid_preflight_<circuit>_validation.png   QSS v(s) per set, fast / slow panels, with
                                            the grid top and the G0 pass line
  grid_preflight_engineering.png            QSS peak vs terminal speed per set,
                                            world and circuit, against each grid top

Modes:
  run     [--circuit suzuka monza]  build, solve the QSS laps, save, report
  report  [--circuit suzuka monza]  re-print and re-draw from the saved file (no OpenF1)
Saved: data/grid_preflight/grid_preflight_<circuit>.npz (gitignored).

Run (repo root; a few minutes, OpenF1 cached after the first run):
  .venv\\Scripts\\python -u scripts\\grid_preflight.py run > data\\grid_preflight.txt 2>&1

MELBOURNE (Gate 2b, decision 82 (a): before any Melbourne solve; registered BEFORE the
run) [grip not validated at Melbourne]. Set r26 only (decision 75 (a)), both worlds of
the Suzuka-car transfer (q_d 0.4798 / 0.9347, mu 1.6575 x1.1 / x0.9, q_l^C 3.3321;
decisions 76-78), grid 100 m/s (registry default), pass line 356.4 km/h. G0, C1, C2
judged per case as above. GP1-GP4 stay scoped to Suzuka and Monza (they were
registered for those circuits); a bare run (no --circuit) runs those two only.
Prediction (PASS / PREDICTION MISSED, recorded):
  GPM  Melbourne r26 passes G0 in both worlds. Basis: the R26 quali curve (C5.2.8 ii)
       tapers deploy to 0 at 355 km/h, so the full-deploy QSS settles at its taper
       equilibrium, below 355 km/h: Suzuka r26, the same car, peaked at 349.0 / 317.2
       km/h, and every R26-taper peak sat within 1 km/h of its flat-road terminal speed
       (record above). The Melbourne windows run (default 120 m/s QSS ceiling, R26)
       peaked at 348.3 km/h.
Failure rule: as above (one grid per circuit, first grid point >= 1.06 x the highest
peak, applied only once locked); no Melbourne lap exists yet, so no table check.
  .venv\\Scripts\\python -u scripts\\grid_preflight.py run --circuit melbourne > data\\grid_preflight_melbourne.txt 2>&1

Melbourne RUN RECORD (data\\grid_preflight_melbourne.txt) [grip not validated at
Melbourne]. Grid 100 m/s, pass line 356.4 km/h; m 772 kg; steepest descent -0.05 deg;
rules R26:overtake_active (C5.2.8 ii).
  r26 fast  QSS peak 348.3 km/h at s 3203 m (lap 75.068 s); flat-road terminal 348.3,
            descent terminal 348.3: G0, C1, C2 PASS
  r26 slow  QSS peak 317.1 km/h at s 3191 m (lap 84.348 s); terminal 317.8 / 317.9:
            G0, C1, C2 PASS
G0 PASS 2/2, C1 PASS 2/2, C2 PASS 2/2. GPM PASS. Failure rule: no G0 FAIL -> grid top
stays 100 m/s (registry default, now judged). Both peaks sit at the end of W3, just
before T9 braking; the fast world reaches its taper equilibrium there (peak = terminal
speed), 8.1 km/h under the pass line. GP1-GP4 print n/a: not run (Suzuka / Monza only).
Note: grid_preflight_engineering.png is one figure for every circuit in the run, so a
Melbourne-only run overwrites it; `report --circuit suzuka monza` re-draws theirs from
the saved files (no OpenF1).

LAMBDA WORLDS (registered BEFORE the run). Interior points of the bracket line,
world/circuits.py LAMBDAS (lam25 / lam50 / lam75; q_d and mu_scale together, slow end
0, fast end 1), before any solve in them. Sets r26, r27 (the crossover sets); circuits
Suzuka, Monza; 12 cases. Grids as in world/circuits.py (Suzuka 112.1429, Monza 120
m/s). G0, C1, C2 judged per case as above; GP1-GP4 judge fast / slow cases only.
Predictions (PASS / PREDICTION MISSED, recorded):
  GPL1  every lambda case passes G0. Basis: every r26 / r27 endpoint peak (record
        above) is below its pass line, Monza fast r27 by 21.8 km/h.
  GPL2  each lambda peak lies within [min, max] of its set's slow and fast endpoint
        peaks, widened by C1_TOL_MS (the QSS explicit-step allowance). Basis: lower q_d
        and higher mu raise the forward pass; not a bound, since lower q_d also lowers
        the braking pass (drag helps braking). Endpoints read from the saved fast /
        slow file of the same circuit; NOT JUDGED without it.
Failure rule: as above. A Monza lambda G0 FAIL stops the sweep there (its frozen
references have no table check here): a separate decision.
Saved: data/grid_preflight/grid_preflight_<circuit>_lambda.npz (the fast / slow file
is not touched). Figures: grid_preflight_<circuit>_lambda_validation.png (QSS v(s) per
lambda world), grid_preflight_lambda_engineering.png (peak along the bracket line).
  .venv\\Scripts\\python -u scripts\\grid_preflight.py run --lambda > data\\grid_preflight_lambda.txt 2>&1

Lambda RUN RECORD (data\\grid_preflight_lambda.txt). QSS peaks [km/h], lam25 / lam50 /
lam75 (endpoints slow .. fast from the v20 record):
  Suzuka  r26 329.0 / 340.0 / 344.5 (317.2 .. 349.0)   r27 324.4 / 337.4 / 352.0
          (312.7 .. 368.4); q_d 0.82098 / 0.70725 / 0.59352, mu 1.6575 (live fit)
  Monza   r26 344.9 / 347.7 / 350.5 (342.3 .. 353.5)   r27 361.5 / 374.7 / 389.6
          (349.8 .. 406.6); q_d 0.56122 / 0.49135 / 0.42148, mu 1.5742 / 1.6570 / 1.7399
G0, C1, C2 PASS 12/12. GPL1 PASS, GPL2 PASS (every peak strictly inside its endpoint
range; every set rises with lambda). Failure rule: no G0 FAIL, grid tops unchanged
(Suzuka 112.1429, Monza 120 m/s). Highest peak Monza r27 lam75, 38.8 km/h under the
pass line. Monza r26 peaks sit on their descent terminal speed (taper equilibrium,
as at the endpoints).
Note (not a check): the full-deploy QSS has no energy limit, so its r26 / r27 order
is not L2. Suzuka QSS r26 leads at lam25 and lam50 and trails at lam75.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from collocate_gate1 import (GRID_MARGIN_MS, V_GRID_LO, V_GRID_STEP,  # noqa: E402
                             cap_grid, grid_headroom_ok)

OUT_DIR = HERE.parent / "data" / "grid_preflight"
CIRCUITS = ("suzuka", "monza", "melbourne")
DEFAULT_CIRCUITS = ("suzuka", "monza")   # a bare run re-runs no new circuit
V20_CIRCUITS = ("suzuka", "monza")       # GP1-GP4 were registered for these
MEL_LABEL = "grip not validated at Melbourne"     # decision 78 (a)
WORLD_NAMES = ("fast", "slow")
LAMBDA_SETS = ("r26", "r27")
LAMBDA_KEYS = ("suzuka", "monza")
V_CEIL_PREFLIGHT = 150.0      # m/s; QSS straight-line ceiling for this check only
RAISE_FACTOR = 1.06           # decision 29h headroom, reused by the failure rule
C1_TOL_MS = 0.1               # m/s; QSS explicit-step overshoot allowance
TBL_TOL_PICE_KW = 0.01        # kW; T1, ICE b-spline
TBL_TOL_LIN_KW = 1e-6         # kW; T1, linear tables
REF_VERSION, REF_DS, REF_CAPS = "R26", 6.0, (8.5, 4.0)
GP1_SETS = ("r26", "r26_l_fuel", "r26_l_soc", "r26_l_ers", "r27_a5")
GP4_SETS = ("r27", "r26_l_deploy", "r27_a7")
MS_TO_KMH = 3.6


def sets_for(circuit):
    """The Step 5 set list of a circuit (ladder_w8 is the one source)."""
    import ladder_w8 as lw
    if circuit == "suzuka":
        return tuple(lw.SETS)
    if circuit == "monza":
        return tuple(lw.MZ_SETS) + ("r27_a5",)
    if circuit == "melbourne":
        return tuple(lw.MEL_SETS)          # decision 75 (a): R26 only
    raise KeyError(circuit)


# ------------------------------------------------------------------ pure ------
def raised_grid_hi(v_peak, factor=RAISE_FACTOR):
    """Failure rule: the first grid point (V_GRID_LO + k * V_GRID_STEP) at or above
    factor * v_peak [m/s]. The result is a valid cap_grid top (same step), so every
    grid point below the old top is unchanged."""
    k = int(np.ceil((factor * float(v_peak) - V_GRID_LO) / V_GRID_STEP - 1e-9))
    v_hi = V_GRID_LO + k * V_GRID_STEP
    cap_grid(v_hi)                         # raises if not on the step
    return float(v_hi)


def terminal_speed(force_net, v_lo=5.0, v_hi=V_CEIL_PREFLIGHT):
    """Speed [m/s] where force_net(v) = drive - resistance crosses zero (falling).
    +inf if the car still accelerates at v_hi; v_lo if it cannot hold v_lo."""
    from scipy.optimize import brentq
    f_lo, f_hi = float(force_net(v_lo)), float(force_net(v_hi))
    if f_hi > 0.0:
        return float("inf")
    if f_lo <= 0.0:
        return float(v_lo)
    return float(brentq(force_net, v_lo, v_hi, xtol=1e-6))


def judge_case(v_peak, v_grid_hi, v_term_desc, v_ceiling_default):
    """Registered checks for one set x world: G0, C1, C2 (booleans)."""
    return dict(G0=grid_headroom_ok(v_peak, v_grid_hi),
                C1=bool(v_peak <= v_term_desc + C1_TOL_MS),
                C2=grid_headroom_ok(v_peak, v_ceiling_default))


def judge_predictions(cases):
    """cases: {(circuit, set, world): dict with G0}. Returns {GPk: True/False/None}
    (None = no case of that prediction was run)."""
    def g0(sel):
        hit = [c["G0"] for k, c in cases.items() if sel(*k)]
        return hit
    gp1 = g0(lambda c, s, w: c in V20_CIRCUITS and s in GP1_SETS and w in WORLD_NAMES)
    gp2 = g0(lambda c, s, w: c in V20_CIRCUITS and w == "slow")
    gp3 = g0(lambda c, s, w: c == "monza" and s in ("r26", "r27", "r27_a5")
             and w in WORLD_NAMES)
    gp4 = g0(lambda c, s, w: c == "suzuka" and w == "fast" and s in GP4_SETS)
    gpm = g0(lambda c, s, w: c == "melbourne" and s == "r26")
    out = dict(GP1=all(gp1) if gp1 else None,
               GP2=all(gp2) if gp2 else None,
               GP3=all(gp3) if gp3 else None,
               GP4=(not all(gp4)) if gp4 else None)
    if gpm:                                # Melbourne cases only (decision 82 (a))
        out["GPM"] = all(gpm)
    return out


def judge_gpl2(peak, ends, tol=C1_TOL_MS):
    """GPL2 for one case: peak [m/s] within [min, max] of the endpoint peaks, +-tol.
    ends None (no endpoint file) -> None."""
    if ends is None:
        return None
    lo, hi = min(ends), max(ends)
    return bool(lo - tol <= peak <= hi + tol)


def judge_lambda(cases, ends):
    """cases: {(circuit, set, lambda world): dict with G0, peak}; ends: {(circuit,
    set): (slow peak, fast peak)}. Returns ({GPL1, GPL2}, {case: GPL2 bool or None})."""
    per = {k: judge_gpl2(c["peak"], ends.get(k[:2])) for k, c in cases.items()}
    judged = [v for v in per.values() if v is not None]
    gpl2 = None if len(judged) < len(per) or not judged else all(judged)
    return dict(GPL1=all(c["G0"] for c in cases.values()) if cases else None,
                GPL2=gpl2), per


def endpoint_peaks(key, sets=LAMBDA_SETS):
    """{(circuit, set): (slow, fast) peak [m/s]} from the saved fast / slow file."""
    d = load_saved(key)
    if d is None:
        return {}
    si = [str(s) for s in d["sets"]]
    wi = [str(w) for w in d["worlds"]]
    return {(key, s): (float(d["peak"][si.index(s), wi.index("slow")]),
                       float(d["peak"][si.index(s), wi.index("fast")]))
            for s in sets if s in si}


def table_deltas(tab_old, tab_new, v_eval):
    """T1: max |difference| [kW] of each cap interpolant between two grids, built as
    the kernel builds them (collocation._interp: ICE b-spline, the rest linear),
    evaluated at the speeds v_eval [m/s]. tab_*: build_cap_tables output tuples
    (v_grid, pice [W], dep, tq_dep, tq_har [kW])."""
    from stresstest.physics.collocation import _interp
    v = np.asarray(v_eval, float).ravel()
    kinds = (("pice", 1, "bspline", 1e-3), ("dep", 2, "linear", 1.0),
             ("tq_dep", 3, "linear", 1.0), ("tq_har", 4, "linear", 1.0))
    out = {}
    for name, i, kind, to_kw in kinds:
        f_o = _interp(name + "_o", tab_old[0], tab_old[i], kind)
        f_n = _interp(name + "_n", tab_new[0], tab_new[i], kind)
        d = np.abs(np.asarray(f_n(v)).ravel() - np.asarray(f_o(v)).ravel()) * to_kw
        out[name] = float(np.max(d))
    return out


def t1_ok(deltas):
    return bool(deltas["pice"] <= TBL_TOL_PICE_KW
                and max(deltas["dep"], deltas["tq_dep"], deltas["tq_har"]) <= TBL_TOL_LIN_KW)


# ------------------------------------------------------------------- run ------
def build_circuit(key):
    """World, grip, gears and QSS mesh of one circuit, exactly as
    mesh_convergence.setup builds them (rule-free; once per circuit)."""
    from stresstest.physics.mass import min_mass
    from stresstest.world.align import align_car_data
    from stresstest.world.circuits import get_circuit
    from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy
    from plot_gate1_qss import (DS_MESH, build_gears, build_world, fit_grip,
                                held_value_mask, resample)
    circ = get_circuit(key)
    trace = load_fastest_lap_xy(circ.year, circ.country, circ.session,
                                circuit=circ.openf1_short)
    car = load_car_data(circ.year, circ.country, circ.session, circuit=circ.openf1_short)
    m = min_mass("qualifying")
    world = build_world(trace)
    aligned = align_car_data(trace, car)
    bad = held_value_mask(aligned.speed)
    grip_live = fit_grip(world, aligned, m) if circ.grip_fixed is None else None
    sched, _ = build_gears(car, trace)
    s_u, kappa_u, theta_u, _, _ = resample(world, aligned, bad, DS_MESH)
    return dict(circ=circ, m=m, world=world, grip_live=grip_live, sched=sched,
                s=s_u, kappa=kappa_u, theta=theta_u)


def world_car(cb, world_name):
    """(q_d, mu, q_l) of one bracket world, as mesh_convergence.setup sets them."""
    from stresstest.world.circuits import bracket_world
    w = bracket_world(cb["circ"], world_name)
    if cb["circ"].grip_fixed is None:
        return w["q_d"], cb["grip_live"].mu, cb["grip_live"].q_l
    return w["q_d"], cb["circ"].grip_fixed[0] * w["mu_scale"], cb["circ"].grip_fixed[1]


def run_circuit(key, sets=None, worlds=WORLD_NAMES, suffix=""):
    from stresstest.physics import qss
    from stresstest.physics.eom import resistive_force
    from stresstest.rulebook.loader import load_rulebook
    from stresstest.rulebook.session import quali_deploy_key
    from plot_gate1_qss import make_closures
    cb = build_circuit(key)
    sets = sets or sets_for(key)
    th_min = float(np.min(cb["theta"]))
    n = (len(sets), len(worlds))
    peak, vt_flat, vt_desc, q_d_a, mu_a, q_l_a = (np.full(n, np.nan) for _ in range(6))
    s_peak = np.full(n, np.nan)
    v_prof = np.full(n + (len(cb["s"]),), np.nan)
    keys, rules = [], []
    for i, st in enumerate(sets):
        rb = load_rulebook(st)
        rules.append(f"{rb.name}:{quali_deploy_key(rb)}")
        drive, deploy = make_closures(rb, cb["sched"])
        for j, wn in enumerate(worlds):
            q_d, mu, q_l = world_car(cb, wn)
            res = qss.solve_qss(cb["s"], cb["kappa"], cb["theta"], cb["m"], mu, q_l,
                                q_d, drive, deploy, lap_length=cb["world"]["lap_length"],
                                v_ceiling=V_CEIL_PREFLIGHT)
            v = np.asarray(res.v, float)

            def net(vv, th):
                return float(drive(vv, 0)) - float(resistive_force(cb["m"], vv, th,
                                                                    q_d, q_l))
            peak[i, j] = float(np.max(v))
            s_peak[i, j] = float(cb["s"][int(np.argmax(v))])
            vt_flat[i, j] = terminal_speed(lambda vv: net(vv, 0.0))
            vt_desc[i, j] = terminal_speed(lambda vv: net(vv, th_min))
            q_d_a[i, j], mu_a[i, j], q_l_a[i, j] = q_d, mu, q_l
            v_prof[i, j] = v
            print(f"   {key} {st:13s} {wn}: QSS peak {MS_TO_KMH*peak[i, j]:6.1f} km/h "
                  f"at s {s_peak[i, j]:6.0f} m (lap {res.lap_time_s:.3f} s)", flush=True)
        keys.append(st)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    np.savez(OUT_DIR / f"grid_preflight_{key}{suffix}.npz", sets=np.array(keys),
             worlds=np.array(worlds), rules=np.array(rules), s=cb["s"],
             v=v_prof, peak=peak, s_peak=s_peak, vt_flat=vt_flat, vt_desc=vt_desc,
             q_d=q_d_a, mu=mu_a, q_l=q_l_a, theta_min=th_min, m=cb["m"],
             v_grid_hi=cb["circ"].v_grid_hi, v_ceiling_default=qss.V_CEILING_DEFAULT,
             v_ceil_preflight=V_CEIL_PREFLIGHT)
    return cb


def load_saved(key, suffix=""):
    f = OUT_DIR / f"grid_preflight_{key}{suffix}.npz"
    if not f.exists():
        return None
    return dict(np.load(f, allow_pickle=False))


def cases_of(key, d):
    out = {}
    for i, st in enumerate(d["sets"]):
        for j, wn in enumerate(d["worlds"]):
            c = judge_case(d["peak"][i, j], float(d["v_grid_hi"]), d["vt_desc"][i, j],
                           float(d["v_ceiling_default"]))
            c.update(peak=float(d["peak"][i, j]), vt_flat=float(d["vt_flat"][i, j]),
                     vt_desc=float(d["vt_desc"][i, j]), s_peak=float(d["s_peak"][i, j]))
            out[(key, str(st), str(wn))] = c
    return out


def table_check_suzuka(cb, v_hi_new):
    """T1 against the R26 Suzuka references (best-of, both worlds, both caps).
    Returns (rows, ok) or (None, None) if no reference exists."""
    import mesh_convergence as mc
    from collocate_gate1 import build_cap_tables
    from stresstest.rulebook.loader import load_rulebook
    rb = load_rulebook(REF_VERSION.lower())
    v_hi_old = float(cb["circ"].v_grid_hi)
    tab_o = build_cap_tables(rb, cb["sched"], v_grid_hi=v_hi_old)
    tab_n = build_cap_tables(rb, cb["sched"], v_grid_hi=v_hi_new)
    rows, oks = [], []
    for wn in WORLD_NAMES:
        for cap in REF_CAPS:
            try:
                d, st = mc.load_best(mc.results_dir(REF_VERSION, "suzuka", wn), REF_DS, cap)
            except FileNotFoundError:
                rows.append((wn, cap, None, None, None))
                continue
            dl = table_deltas(tab_o, tab_n, d["v"])
            ok = t1_ok(dl)
            oks.append(ok)
            rows.append((wn, cap, st, dl, ok))
    return rows, (all(oks) if oks else None)


def pf(b):
    return "PASS" if b else "FAIL"


def pm(b):
    return "n/a (not run)" if b is None else ("PASS" if b else "PREDICTION MISSED")


def report(keys, built=None):
    built = built or {}
    cases, data = {}, {}
    for key in keys:
        d = load_saved(key)
        if d is None:
            print(f"=== {key}: no saved preflight (run it first) ===")
            continue
        data[key] = d
        cases.update(cases_of(key, d))
    if not cases:
        return
    for key, d in data.items():
        vh = float(d["v_grid_hi"])
        print(f"\n=== G0 grid pre-flight [{key}]: grid top {vh:g} m/s "
              f"({MS_TO_KMH*vh:.1f} km/h), pass line {MS_TO_KMH*(vh-GRID_MARGIN_MS):.1f} "
              f"km/h; m {float(d['m']):g} kg; steepest descent "
              f"{np.degrees(float(d['theta_min'])):.2f} deg ===")
        if key == "melbourne":
            print(f"   [{MEL_LABEL}]")
        print(f"   {'set':13s} {'world':5s} {'peak':>7s} {'flat-term':>9s} "
              f"{'desc-term':>9s}  G0    C1    C2    (km/h)")
        for i, st in enumerate(d["sets"]):
            for wn in d["worlds"]:
                c = cases[(key, str(st), str(wn))]
                print(f"   {str(st):13s} {str(wn):5s} {MS_TO_KMH*c['peak']:7.1f} "
                      f"{MS_TO_KMH*c['vt_flat']:9.1f} {MS_TO_KMH*c['vt_desc']:9.1f}  "
                      f"{pf(c['G0']):5s} {pf(c['C1']):5s} {pf(c['C2']):5s}")
            print(f"   {'':13s} rules {str(d['rules'][i])}")
    print("\n=== registered checks ===")
    for chk in ("G0", "C1", "C2"):
        bad = [k for k, c in cases.items() if not c[chk]]
        print(f"   {chk}: {pf(not bad)}  ({len(cases) - len(bad)}/{len(cases)} cases)"
              + (f"  failing: {', '.join('/'.join(k) for k in bad)}" if bad else ""))
    print("\n=== predictions ===")
    for gp, val in judge_predictions(cases).items():
        print(f"   {gp}: {pm(val)}")
    print("\n=== failure rule ===")
    for key, d in data.items():
        fails = [k for k, c in cases.items() if k[0] == key and not c["G0"]]
        if not fails:
            print(f"   {key}: no G0 FAIL -> grid top stays {float(d['v_grid_hi']):g} m/s")
            continue
        top = float(np.nanmax(d["peak"]))
        v_new = raised_grid_hi(top)
        print(f"   {key}: G0 FAIL in {len(fails)} case(s); highest QSS peak "
              f"{MS_TO_KMH*top:.1f} km/h -> proposed v_grid_hi {v_new:.4f} m/s "
              f"({MS_TO_KMH*v_new:.1f} km/h) = first grid point >= {RAISE_FACTOR} x peak. "
              f"Not applied: world/circuits.py changes only once locked.")
        if key != "suzuka":
            print("   no v20 laps exist at this circuit: no table check needed")
            continue
        if key not in built:
            print("   T1 table check needs the gear fit: run mode only")
            continue
        rows, ok = table_check_suzuka(built[key], v_new)
        for wn, cap, st, dl, okr in rows:
            if dl is None:
                print(f"   T1 {wn} {cap:g} MJ: no R26 reference found")
                continue
            print(f"   T1 {wn} {cap:g} MJ (best-of '{st}'): |dP_ice| {dl['pice']:.2e} kW, "
                  f"|d deploy| {dl['dep']:.1e}, |d tq_dep| {dl['tq_dep']:.1e}, "
                  f"|d tq_har| {dl['tq_har']:.1e} kW  {pf(okr)}")
        print(f"   T1: {'n/a' if ok is None else pf(ok)}")
    draw(data, cases)


# --------------------------------------------------------------- figures ------
def draw(data, cases):
    draw_profiles(data)
    draw_engineering(data)


def draw_profiles(data, suffix=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for key, d in data.items():
        v = np.asarray(d["v"], float)
        if not (np.all(np.isfinite(v)) and v.min() > 0 and v.max() < V_CEIL_PREFLIGHT + 1):
            print(f"   figure {key}: speed profile out of range -- not drawn")
            continue
        vh = float(d["v_grid_hi"])
        nw = len(d["worlds"])
        fig, axes = plt.subplots(nw, 1, figsize=(11, 3.5 * nw), sharex=True)
        for j, (ax, wn) in enumerate(zip(axes, d["worlds"])):
            for i, st in enumerate(d["sets"]):
                ax.plot(d["s"] / 1e3, MS_TO_KMH * v[i, j], lw=0.9, label=str(st))
            ax.axhline(MS_TO_KMH * vh, color="k", lw=1.2, label="grid top")
            ax.axhline(MS_TO_KMH * (vh - GRID_MARGIN_MS), color="k", ls="--", lw=1.0,
                       label="G0 pass line")
            ax.set_ylabel(f"QSS v [km/h] ({wn})")
            ax.set_ylim(0.0, MS_TO_KMH * max(vh + 3, float(np.max(v)) + 3))
            ax.grid(alpha=0.3)
        axes[0].legend(fontsize=7, ncol=4, loc="lower right")
        axes[-1].set_xlabel("lap distance s [km]")
        fig.suptitle(f"G0 validation: QSS upper-bound speed per set, {key} "
                     f"(grid top {MS_TO_KMH*vh:.0f} km/h)")
        fig.tight_layout()
        fig.savefig(HERE / f"grid_preflight_{key}{suffix}_validation.png", dpi=130)
        plt.close(fig)


def draw_engineering(data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, len(data), figsize=(6 * len(data), 5), squeeze=False)
    for ax, (key, d) in zip(axes[0], data.items()):
        vh = float(d["v_grid_hi"])
        x = np.arange(len(d["sets"]))
        for j, (wn, mk) in enumerate(zip(d["worlds"], ("o", "s"))):
            pk = MS_TO_KMH * np.asarray(d["peak"])[:, j]
            vt = MS_TO_KMH * np.minimum(np.asarray(d["vt_flat"])[:, j], V_CEIL_PREFLIGHT)
            off = -0.15 if j == 0 else 0.15
            ax.plot(x + off, pk, mk, label=f"QSS peak ({wn})")
            ax.plot(x + off, vt, mk, mfc="none", label=f"flat-road terminal ({wn})")
        ax.axhline(MS_TO_KMH * vh, color="k", lw=1.2, label="grid top")
        ax.axhline(MS_TO_KMH * (vh - GRID_MARGIN_MS), color="k", ls="--", lw=1.0,
                   label="G0 pass line")
        ax.set_xticks(x)
        ax.set_xticklabels([str(s) for s in d["sets"]], rotation=45, ha="right",
                           fontsize=8)
        ax.set_ylabel("speed [km/h]")
        ax.set_title(f"{key}: peak speed vs the cap-table grid")
        ax.grid(alpha=0.3)
    axes[0][0].legend(fontsize=7)
    fig.suptitle("G0 engineering: how close each rule set runs to the grid top")
    fig.tight_layout()
    fig.savefig(HERE / "grid_preflight_engineering.png", dpi=130)
    plt.close(fig)


def report_lambda(keys, built=None):
    from stresstest.world.circuits import LAMBDAS
    built = built or {}
    cases, data, ends = {}, {}, {}
    for key in keys:
        d = load_saved(key, "_lambda")
        if d is None:
            print(f"=== {key}: no saved lambda preflight (run it first) ===")
            continue
        data[key] = d
        cases.update(cases_of(key, d))
        ends.update(endpoint_peaks(key))
    if not cases:
        return
    gpl, per = judge_lambda(cases, ends)
    for key, d in data.items():
        vh = float(d["v_grid_hi"])
        print(f"\n=== G0 grid pre-flight, lambda worlds [{key}]: grid top {vh:g} m/s "
              f"({MS_TO_KMH*vh:.1f} km/h), pass line {MS_TO_KMH*(vh-GRID_MARGIN_MS):.1f} "
              f"km/h; m {float(d['m']):g} kg ===")
        print(f"   {'set':5s} {'world':5s} {'lam':>5s} {'q_d':>8s} {'mu':>6s} {'peak':>7s} "
              f"{'desc-term':>9s} {'slow..fast end peaks':>21s}  G0    C1    C2    GPL2")
        for i, st in enumerate(d["sets"]):
            for j, wn in enumerate(d["worlds"]):
                k = (key, str(st), str(wn))
                c, e = cases[k], ends.get(k[:2])
                rng = (f"{MS_TO_KMH*e[0]:7.1f} .. {MS_TO_KMH*e[1]:7.1f}" if e
                       else "n/a".rjust(18))
                print(f"   {str(st):5s} {str(wn):5s} {LAMBDAS[str(wn)]:5.2f} "
                      f"{float(d['q_d'][i, j]):8.5f} {float(d['mu'][i, j]):6.4f} "
                      f"{MS_TO_KMH*c['peak']:7.1f} {MS_TO_KMH*c['vt_desc']:9.1f} "
                      f"{rng:>21s}  {pf(c['G0']):5s} {pf(c['C1']):5s} {pf(c['C2']):5s} "
                      f"{pm(per[k])}")
            print(f"   {'':5s} rules {str(d['rules'][i])}")
    print("\n=== registered checks ===")
    for chk in ("G0", "C1", "C2"):
        bad = [k for k, c in cases.items() if not c[chk]]
        print(f"   {chk}: {pf(not bad)}  ({len(cases) - len(bad)}/{len(cases)} cases)"
              + (f"  failing: {', '.join('/'.join(k) for k in bad)}" if bad else ""))
    print("\n=== predictions ===")
    for gp, val in gpl.items():
        print(f"   {gp}: {pm(val)}")
    print(f"   (GPL2 tolerance C1_TOL_MS {C1_TOL_MS:g} m/s = {MS_TO_KMH*C1_TOL_MS:.2f} km/h)")
    print("\n=== failure rule ===")
    for key, d in data.items():
        fails = [k for k, c in cases.items() if k[0] == key and not c["G0"]]
        if not fails:
            print(f"   {key}: no G0 FAIL -> grid top stays {float(d['v_grid_hi']):g} m/s")
            continue
        top = float(np.nanmax(d["peak"]))
        v_new = raised_grid_hi(top)
        print(f"   {key}: G0 FAIL in {len(fails)} case(s); highest QSS peak "
              f"{MS_TO_KMH*top:.1f} km/h -> proposed v_grid_hi {v_new:.4f} m/s. Not applied.")
        if key != "suzuka":
            print("   STOP: no table check for this circuit's frozen references here; "
                  "a separate decision.")
            continue
        if key not in built:
            print("   T1 table check needs the gear fit: run mode only")
            continue
        rows, ok = table_check_suzuka(built[key], v_new)
        for wn, cap, st, dl, okr in rows:
            if dl is None:
                print(f"   T1 {wn} {cap:g} MJ: no R26 reference found")
                continue
            print(f"   T1 {wn} {cap:g} MJ (best-of '{st}'): |dP_ice| {dl['pice']:.2e} kW, "
                  f"|d deploy| {dl['dep']:.1e} kW  {pf(okr)}")
        print(f"   T1: {'n/a' if ok is None else pf(ok)}")
    draw_profiles(data, "_lambda")
    draw_lambda_engineering(data, ends)


def draw_lambda_engineering(data, ends):
    """Peak along the bracket line: endpoints (open) and lambda worlds (filled)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from stresstest.world.circuits import LAMBDAS
    fig, axes = plt.subplots(1, len(data), figsize=(6 * len(data), 5), squeeze=False)
    for ax, (key, d) in zip(axes[0], data.items()):
        vh = float(d["v_grid_hi"])
        lam = np.array([LAMBDAS[str(w)] for w in d["worlds"]])
        for i, st in enumerate(d["sets"]):
            pk = MS_TO_KMH * np.asarray(d["peak"], float)[i]
            line, = ax.plot(lam, pk, "o", label=f"{st} lambda worlds")
            e = ends.get((key, str(st)))
            if e:
                xe = np.array([0.0, 1.0])
                ye = MS_TO_KMH * np.array(e)
                ax.plot(xe, ye, "o", mfc="none", color=line.get_color(),
                        label=f"{st} slow / fast")
                ax.plot(xe, ye, ":", lw=0.8, color=line.get_color())
        ax.axhline(MS_TO_KMH * (vh - GRID_MARGIN_MS), color="k", ls="--", lw=1.0,
                   label="G0 pass line")
        ax.set_xlabel("lambda (0 = slow world, 1 = fast world)")
        ax.set_ylabel("QSS peak speed [km/h]")
        ax.set_xlim(-0.05, 1.05)
        ax.set_title(f"{key}: peak along the bracket line")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.suptitle("G0 engineering, lambda worlds: dotted = straight line between "
                 "the endpoint peaks (a guide, not a model)")
    fig.tight_layout()
    fig.savefig(HERE / "grid_preflight_lambda_engineering.png", dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("mode", choices=("run", "report"))
    ap.add_argument("--circuit", nargs="+", choices=CIRCUITS,
                    default=list(DEFAULT_CIRCUITS))
    ap.add_argument("--lambda", dest="lam", action="store_true",
                    help="lambda worlds, r26 / r27, Suzuka / Monza")
    a = ap.parse_args()
    built = {}
    if a.lam:
        from stresstest.world.circuits import LAMBDAS
        keys = [k for k in a.circuit if k in LAMBDA_KEYS]
        if a.mode == "run":
            for key in keys:
                print(f"=== building {key} (lambda worlds) ===", flush=True)
                built[key] = run_circuit(key, LAMBDA_SETS, tuple(LAMBDAS), "_lambda")
        report_lambda(keys, built)
        return
    if a.mode == "run":
        for key in a.circuit:
            print(f"=== building {key} ===", flush=True)
            built[key] = run_circuit(key)
    report(a.circuit, built)


if __name__ == "__main__":
    main()