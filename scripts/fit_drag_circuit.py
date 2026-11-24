"""Per-circuit drag fit q_d^S: acceleration (work-energy) least squares + trap bracket.

Decision 29c (c), build step 3 of decision 29 (Monza).
Fits BOTH registered circuits in one run: Monza is the
target, Suzuka the control (the same method on the circuit whose q_d^S = 0.73 is
committed). Rule version of the drive force: R26 (the 2026 car the data was driven
under; quali deploy via rulebook.session -> overtake_inactive, A2). Prints the
Monza value for world/circuits.py; it is NOT written there by this script.

Why not the v10 trap alone 
at Monza the on-power peak (342 km/h, 431 m) is the START of a 9 km/h decay at full throttle, so the
deploy at the peak is not known; the trap reads q_d too high by F_K(v*)/v*^2 if the
car deployed nothing there (0.07 kg/m at Monza) and without bound if it harvested.

DERIVATION
Arc-length EOM (physics/eom.py; Milliken & Milliken, Race Car Vehicle Dynamics,
Ch. 2), on a straight on power:
    m(1+gamma) v dv/ds = F_drive(v) - q_d v^2 - c_rr (m g cos th + q_l v^2) - m g sin th
Integrated from the run start s_0 (work-energy theorem), with
g(s) = F_drive(v) - c_rr N - m g sin th evaluated at the MEASURED v:
    0.5 m(1+gamma) v(s)^2 - int_{s0}^{s} g ds  =  c_0 - q_d int_{s0}^{s} v^2 ds
Linear in (c_0, q_d): ordinary least squares with an intercept (Draper & Smith,
Applied Regression Analysis, 3rd ed., Ch. 1-2); integrals by the trapezoid rule over
the samples; sigma_q from the OLS covariance. No derivative of the measured speed is
taken: integer-km/h speed noise enters only the left side, sample by sample.
F_drive = full legal deploy (make_closures, R26). This is the premise of the method:
the car deploys the rule maximum while it ACCELERATES.
Window (v10 knobs, imported from fit_gate1_drag_accel): clean, throttle >= THR_MIN,
brake <= BRK_MAX, v >= V_FIT_FLOOR, |kappa| <= KAPPA_MAX; the contiguous run that
holds the on-power speed maximum of the timed lap, taken as ONE PHYSICAL PASS IN
TIME (decision 29d): location kept from PAD_S before the lap start, car_data aligned
on that extended trace, samples ordered by time, s = distance along the pass; the
run may start before the line (the run onto the line from the previous lap). It
ENDS AT THE PEAK (the post-peak decay is excluded: the car is not at full deploy).
Grade and curvature are read at lap s = (s - s_line) mod L. Run 1 (below) used a
cyclic run across s = 0 instead and stitched two different passes: not adopted.

Design record
The first version used v10's differentiated form (degree-4 polynomial dv/ds, B = q v^2 through the
origin). On synthetic straights built from the model (true q 0.62, R26 deploy curve,
car_data spacing 0.27 s, integer km/h): bias up to +0.7 % and its residual-step check
false-alarmed on 2 of 4 CLEAN runs (polynomial misfit where the window ends at the
derate kink). The integrated form: bias <= 0.39 % over 72 clean runs. Kept.
Self-protection, measured: a deploy cut ABOVE the ICE-only top speed becomes the
on-power peak, so the window ends at it and only full-deploy samples are fitted. A
cut BELOW it (car still accelerating on ICE) biases q by up to +96 %: C3 catches it.

Held-value guard (plot_gate1_qss.held_value_mask, >= 12 identical consecutive speed
samples = a dropped channel): it cannot tell a genuine top-speed plateau held at one
integer km/h for >= 12 samples (~3 s) from a dead channel, and would mask it (found
on synthetic laps). Measured real plateaus: Suzuka ~7 samples, Monza ~3 (probe,
24 Nov 2026), below 12. A run cut short by it stops the fit with a message (C1).

Trap bracket at the peak s* (fit_gate1_drag.solve_qd):
    q(P) = [F_ICE(v*) + F_K(v*; P) - c_rr N* - m g sin th*] / v*^2
    q_hi: P = the legal deploy at v* (the v10 trap); q_lo: P = 0.
F_ICE = F_full - drive_force(v, 0, P_K,max(v)): exact, drive_force is linear in P.

q_l^C enters through c_rr q_l v^2 (c_rr 0.012). Monza's grip is not identified (run
1: 4 corners), so q_d is also reported at QL_BRACKET = 0.5x / 1x Suzuka's q_l^C
(ASSUMED; decision 29e decides Monza grip): the bracket moves q_d by ~0.02 kg/m.
Basis revised BEFORE run 2 (reason recorded, v18 practice): run 1 judged at the live
grip fit, which is unphysical at Monza (q_l 16.7); run 2 uses q_l^C = QL_DRAG = 3.32
(Suzuka's committed fit) at both circuits -- at Suzuka identical to its live fit.

Rotational inertia gamma: no public value (eom.py: gamma = 0 in v1). The trap is
gamma-free (dv/ds = 0); the acceleration fit is not. Sensitivity at GAMMA_SENS.
eta_th: ICE efficiency 0.45 is ASSUMED (powertrain.py: sweep {0.42, 0.45, 0.48});
F_ICE is proportional to eta_th, so the sweep rescales F_ICE exactly.

CHECKS (PASS/FAIL; registered before the run, Rule 25)
  C0  one pass: the largest time step between fit samples <= GAP_MAX_S (car_data
      ~0.27 s; a longer step is a dropout inside the pass)
  C1  n_fit >= N_FIT_MIN (C3 needs >= 4 samples per half: 2 parameters each)
  C2  forward integration of the fit over the fit run within INTEG_TOL_KMH (v10's
      2.0 km/h, kept). C2 is a MAXIMUM error, so it includes sample noise: clean
      synthetic runs reached 2.07 km/h (rounding only) and 2.43 km/h (+-0.6 km/h
      added noise). A miss up to ~2.5 km/h is not evidence.
  C3  halves agree: q refitted on each half of the fit run;
      |q2 - q1| <= max(2 sqrt(se1^2 + se2^2), C3_FLOOR). C3_FLOOR = 0.0101 kg/m is
      the measured clean-data maximum (72 synthetic runs: q 0.55/0.62/0.70 x ICE
      380/420 kW x derate at -300/0/400/800 m x 3 sampling phases); the OLS sigma
      alone is too tight (it omits the 23 m trapezoid error). Contaminated runs
      (deploy cut while still accelerating, q +59 to +96 %): every one flagged by
      C3 and C2; C3-passing contaminated runs are within 0.9 % of true q.
PREDICTIONS (PASS / PREDICTION MISSED)
  A1  decision 29c agreement: q_lo(1-da) - 2 sigma <= q_hat <= q_hi(1+da) + 2 sigma
      (per circuit), da = 3 A1_DV_KMH / v*: the trap reads q ~ P/v*^3 from an integer
      km/h speed (+-0.5 km/h). The da term was added BEFORE run 2 (sandbox: the trap
      takes v* as a noisy maximum, which reads high and biases q_hi low).
  P1  Monza q_hat in P1_BAND (ASSUMED: low-drag package below Suzuka's 0.73)
  P2  Suzuka control |q_hat - 0.73| <= P2_TOL
  P3  Monza q_hat < Suzuka q_hat

FIGURES 
  fit_drag_circuit_validation.png   work-energy residual along the fit run, halves
  fit_drag_circuit_engineering.png  measured v(s) over the whole on-power run (fit
      part + post-peak), forward-integrated from the run start at q_hat, q_hi, q_lo

DECISION
Synthetic sessions built to reproduce run 1's failure: the car reaches the line from the preparation lap at full
deploy (Suzuka 321 / Monza 329 km/h) and at the END of the timed lap on ICE only (278 /
289 km/h). The time-ordered pass starts 9 s before the line (one pass, C0 0.27 s) and
recovers q 0.7299 (true 0.73) / 0.6198 (true 0.62); P1-P3 PASS. A1 missed at Suzuka by
0.0006 (trap v* = noisy max; da added, see A1); C2 2.43 km/h at Monza (see C2).
Speed noise +-0.6 km/h was added: a smooth synthetic approach to top speed holds one
integer km/h >= 12 samples and the held-value guard masks it (docstring note).

RUN 3 RECORD  -- the ONE refit allowed by the decision 29f stop rule. WINDOW "line", q_l^C 3.32.
Suzuka: line -> peak 6 -> 329 m, n 13, 272 -> 321 km/h. q_hat 0.586 +- 0.026; trap
q_hi 0.733 / q_lo 0.480. C0 PASS (0.68 s), C1 PASS, C2 FAIL (11.8 km/h), C3 PASS (bound
0.35, sigma-dominated), A1 PASS. The acceleration method is NOT TESTABLE on Suzuka's
OpenF1 pass (13 scattered samples); its trap q_hi 0.733 lands on the measured 320-321
km/h plateau (v10's 0.73). Suzuka q_d stays 0.73 (world/circuits.py, unchanged).
Monza: line -> peak 6 -> 444 m, n 19, 303 -> 342 km/h. q_hat 0.3772 +- 0.0032 (gamma
0.05: 0.368; eta_th 0.42/0.48: 0.347/0.408; q_l 1.66: 0.397); trap q_hi 0.4232 / q_lo
0.3587. C0 PASS (0.40 s), C1 PASS, C2 PASS (1.65 km/h), C3 FAIL (q2 - q1 +0.0464 >
0.0261), A1 PASS (as predicted: near q_lo). Residual rises over the first half and
falls over the last ~80 m: the deploy tail before the peak (implied_deploy: r_lo 0.78
at 337 km/h), kept in the window as registered.
P1 MISSED (0.377 not in 0.55-0.70), P2 MISSED (not testable, above), P3 PASS.
OUTCOME (stop rule, registered): Monza fails C3 -> q_d^S is CARRIED AS THE TRAP
BRACKET [0.359, 0.423] kg/m (q_l^C 3.32, ASSUMED pending decision 29e); every Monza
T2 result is run at both ends. q_hat 0.377 is REPORTED, NOT ADOPTED. The per-circuit
drag fit is closed; no further fitting without a new decision.

DECISION 29f OUTCOME (implied_deploy.py run): H1 PASS marginally (step
at the line +0.35 vs threshold 0.34 at q_lo, +0.44 vs 0.34 at q_hi); H2 not triggered.
Monza implied deploy: r ~ 0 at -2.05 s (267 km/h), 0.64-0.74 at -0.87 s, ~1.0 (q_lo)
after the line, 0.78 (q_lo) at 337 km/h before the peak (deploy tailing). Registered
rule -> (b): ONE refit with WINDOW = "line" (line -> peak), applied at both circuits;
checks and predictions unchanged. Stop rule: if Monza fails any of C0-C3 -> carry the
trap bracket [q_lo, q_hi]. The window was NOT trimmed for the tail (no post-hoc
choice).
Before run 3: the C3 floor measured for the whole-run window
does not transfer -- the line -> peak window holds only high-speed samples. Over 270
clean synthetic line -> peak runs (q 0.36-0.73 x ICE 380/420 kW x derate 300/450/600
m x 3 phases x before-line hold 0/0.3/1.0): |q2 - q1| max 0.0261 (median 0.0038),
q bias max 2.5 % (whole-run window: 0.39 %). C3 floor for WINDOW "line" = 0.0261;
the 2.5 % bias is disclosed with any adopted value. Synthetic hold case: q 0.6165
(true 0.62).

RUN 2 RECORD -- NOT ADOPTED
One pass in time (decision 29d), q_l^C 3.32 at both circuits.
Suzuka: pass from lap s 5728 (0.4 s before the line) to the peak at 329 m, n 16,
253 -> 321 km/h. q_hat 0.591 +- 0.020; trap q_hi 0.733 / q_lo 0.480. C0 PASS (0.68 s),
C1 PASS, C2 FAIL (9.45 km/h), C3 PASS (bound 0.23, sigma-dominated), A1 PASS. The
trap's q_hi curve lands on the measured 320-321 km/h plateau; the acceleration samples
scatter (repeated values, e.g. 272/272 then 289: stale samples, inferred).
Monza: pass from lap s 5466 (3.8 s before the line, ~285 m) to the peak at 444 m,
n 33, 250 -> 342 km/h. q_hat 0.482 +- 0.022; trap q_hi 0.423 / q_lo 0.359. C0 PASS
(0.44 s), C1 PASS, C2 FAIL (32.0 km/h), C3 FAIL (q2 - q1 -0.55), A1 MISSED (q_hat ABOVE
the trap bracket). P1 MISSED, P2 MISSED, P3 PASS.
Reading (figures): one physical pass, no seam (C0), yet the same V residual with its
vertex near the control line. Before the line the car accelerates far below a
full-deploy car (250 -> 285 km/h in ~240 m; the model reaches 310 by 200 m); after it
the slope is roughly parallel to the model. INFERRED: deploy held back on the
preparation lap and released at the line (recharge counted line to line). Run 1's
"seam" was the same effect plus the stitching. Tested by implied_deploy.py (decision
29f, stop rule: one diagnostic, at most one more fit, else carry the trap bracket).

RUN 1 RECORD (data/fit_drag_circuit.txt) -- NOT ADOPTED
Suzuka: grip mu 1.657 / q_l 3.323 (= committed fit; bootstrap CI [-0.45, 2.67] /
[-37.8, 6.4]). Fit run 22 -> 505 m, n 12 (the run's pre-s=0 part lies in the
3998-5752 m telemetry hole), 272 -> 321 km/h. q_hat 0.574 +- 0.028; trap q_hi 0.733
(reproduces v10's 0.73: plumbing consistent), q_lo 0.480. C1 PASS, C2 FAIL (7.7 km/h),
C3 PASS (bound 0.273, sigma-dominated), A1 PASS. Residuals +-100 kJ, ~15x the
synthetic +-8 kJ: real data carries noise the synthetic lacked (s from the ~4 Hz
location stream, not only integer-km/h speed) -- inferred, not separated.
Monza: grip mu 0.552 / q_l 16.68 from 4 corners, CI [-4.1, 13.8] / [-16.8, 23.0]:
NOT IDENTIFIED. Fit run 5426 -> 723 m (crosses s = 0), n 33. q_hat 0.392; trap q_hi
0.263, q_lo 0.198. C2 FAIL (32.3 km/h), C3 FAIL (q2 - q1 -0.72), A1 MISSED.
P1 MISSED, P2 MISSED, P3 PASS.
Diagnosis (measured from the run's own output / figures):
 1. SEAM: the cyclic run stitches two different passes. Samples at s > 5426 m are the
    END of the timed lap (the car arriving at the line), samples at s < 723 m its
    START (arriving from the preparation lap). At s = 0 (run distance 320 m) measured
    speed jumps ~288 -> ~308 km/h: the two passes differ by ~20 km/h at the line.
    The work-energy residual is a V with its vertex exactly there. The lap is not
    periodic in telemetry; the synthetic test generated one continuous pass and could
    not see this. The Monza fit is invalid; C2/C3 flagged it as designed.
 2. Monza grip not identified (4 usable corners): q_l^C 16.7 enters both fits through
    c_rr q_l v^2 (c_rr 0.012): -0.16 kg/m vs a q_l near Suzuka's 3.3 -- the trap
    bracket inherits it.
 3. Suzuka control window too short and noisy to test the method (n 12, C2 FAIL);
    P2 is not evidence either way.

Run (repo root):
  .venv\\Scripts\\python scripts\\fit_drag_circuit.py > data\\fit_drag_circuit.txt 2>&1
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fit_gate1_drag import solve_qd                                    # noqa: E402
from fit_gate1_drag_accel import (BRK_MAX, INTEG_TOL_KMH, KAPPA_MAX,   # noqa: E402
                                  THR_MIN, V_FIT_FLOOR, integrate_v)
from plot_gate1_qss import (ETA_TH, RULE_VERSION, build_gears,         # noqa: E402
                            build_world, fit_grip, held_value_mask, make_closures)

from stresstest.physics import powertrain as pt                        # noqa: E402
from stresstest.physics.eom import C_RR_DEFAULT                        # noqa: E402
from stresstest.physics.grip import G_STD, normal_load                 # noqa: E402
from stresstest.physics.mass import min_mass                           # noqa: E402
from stresstest.rulebook.loader import load_rulebook                   # noqa: E402
from stresstest.world.align import align_car_data                      # noqa: E402
from stresstest.world.circuits import get_circuit                      # noqa: E402
from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy  # noqa: E402

HERE = Path(__file__).resolve().parent
CIRCUITS = ("suzuka", "monza")          # control first
WINDOW = "line"                         # fit window: "line" = control line -> peak
                                        # (decision 29f outcome (b), run 3); "pass" =
                                        # whole pass from before the line (runs 2)
PAD_S = 15.0                            # s of the previous lap kept before the line
GAP_MAX_S = 1.0                         # C0: largest time step inside the fit run
QL_BRACKET = (1.66, 3.32)               # kg/m: q_l^C 0.5x / 1x Suzuka's fit (ASSUMED,
                                        # pending decision 29e: Monza grip unidentified)
QL_DRAG = QL_BRACKET[1]                 # q_l^C used by the drag fit at BOTH circuits
N_FIT_MIN = 8                           # C3 halves need >= 4 samples each (2 dof)
C3_FLOOR_LINE = 0.0261                  # kg/m; DERIVED for WINDOW "line": max |q2 - q1|
                                        # over 270 clean synthetic line -> peak runs
C3_FLOOR = 0.0101                       # kg/m; DERIVED: max |q2 - q1| over 72 clean
                                        # synthetic runs (sandbox sweep, docstring)
GAMMA_SENS = 0.05                       # ASSUMED (no public F1 rotating inertia)
ETA_SWEEP = (0.42, 0.45, 0.48)          # ASSUMED (powertrain.py ETA_TH sweep)
# ---- predictions, registered before the run (Rules 13, 25) ----
A1_DV_KMH = 0.5                         # half the 1 km/h OpenF1 speed quantum (Sheppard)
P1_BAND = (0.55, 0.70)                  # kg/m, Monza (ASSUMED band)
SUZUKA_QD = 0.73                        # committed (world/circuits.py)
P2_TOL = 0.05


# ----------------------------------------------------------------- kernel -------
def pass_run(t, v, onp, t_lap0, t_lap1):
    """One physical pass (decision 29d). Inputs in TIME order. Peak = on-power speed
    maximum inside the timed lap [t_lap0, t_lap1]; run = the contiguous on-power
    samples around it (they may start before t_lap0: the run onto the line from the
    previous lap). Returns (run indices, position of the peak in the run)."""
    t = np.asarray(t, float)
    lap = (t >= t_lap0) & (t <= t_lap1)
    i_pk = int(np.argmax(np.where(onp & lap, v, -np.inf)))
    a = i_pk
    while a - 1 >= 0 and onp[a - 1]:
        a -= 1
    b = i_pk
    while b + 1 < len(onp) and onp[b + 1]:
        b += 1
    return np.arange(a, b + 1), i_pk - a


# ----------------------------------------------------------------- driver -------
def build_pass(key, window=None):
    """Data -> one time-ordered pass (decision 29d), shared by the fit and the
    implied-deploy diagnostic (decision 29f). Returns a dict (see the return)."""
    circ = get_circuit(key)
    trace = load_fastest_lap_xy(circ.year, circ.country, circ.session,
                                circuit=circ.openf1_short)
    car = load_car_data(circ.year, circ.country, circ.session, circuit=circ.openf1_short)
    rb = load_rulebook(RULE_VERSION)
    m = min_mass("qualifying")
    world = build_world(trace)
    aligned = align_car_data(trace, car)
    grip = fit_grip(world, aligned, m)
    sched, _ = build_gears(car, trace)
    drive_force_at, deploy_dc_at = make_closures(rb, sched)
    L = world["lap_length"]

    def f_full(v):
        return float(drive_force_at(v, 0))

    def f_k(v):                       # deploy share of the drive force (linear in P_K)
        return float(pt.drive_force(v, 0.0, deploy_dc_at(v, 0)))

    # one continuous pass in TIME (decision 29d): location from PAD_S before the line
    trace_x = load_fastest_lap_xy(circ.year, circ.country, circ.session,
                                  circuit=circ.openf1_short, pad_before_s=PAD_S)
    ax = align_car_data(trace_x, car)
    o = np.argsort(ax.t_abs, kind="stable")
    t = np.asarray(ax.t_abs, float)[o]
    s_x = np.asarray(ax.s, float)[o]                  # distance along the pass [m]
    v = np.asarray(ax.speed, float)[o]
    thr = np.asarray(ax.throttle, float)[o]
    brk = np.asarray(ax.brake, float)[o]
    bad_x = held_value_mask(v)
    t0 = trace_x.t_lap_start
    t1 = t0 + trace_x.lap_duration
    s_line = float(np.interp(t0, t, s_x))             # the control line on the pass

    def s_lap(x):
        return np.mod(np.asarray(x, float) - s_line, L)

    kap = np.interp(s_lap(s_x), world["s_raw"], world["kappa_on_raw"], period=L)
    onp = ((~bad_x) & (thr >= THR_MIN) & (brk <= BRK_MAX) & (v >= V_FIT_FLOOR)
           & (np.abs(kap) <= KAPPA_MAX))
    run, k_pk = pass_run(t, v, onp, t0, t1)
    if (window or WINDOW) == "line":                   # decision 29f outcome (b)
        keep = t[run] >= t0
        k_pk -= int(np.sum(~keep[: k_pk + 1]))
        run = run[keep]
    if k_pk + 1 < N_FIT_MIN:
        raise ValueError(f"{circ.name}: fit run start -> peak holds {k_pk + 1} samples "
                         f"(< {N_FIT_MIN}); see the held-value note in the docstring")
    t_run = t[run]
    gap = float(np.max(np.diff(t_run[: k_pk + 1])))

    def th_of(x):
        return np.interp(s_lap(x), world["s_raw"], world["theta_raw"], period=L)

    return dict(circ=circ, grip=grip, L=L, m=m, t=t, s_x=s_x, v=v, run=run, k_pk=k_pk,
                t0=t0, t1=t1, gap=gap, f_full=f_full, f_k=f_k, th_of=th_of, s_lap=s_lap,
                deploy_dc_at=deploy_dc_at)


def fit_circuit(key):
    p = build_pass(key, WINDOW)
    s_x, v, run, k_pk, m = p["s_x"], p["v"], p["run"], p["k_pk"], p["m"]
    out = fit_run(s_x[run], v[run], k_pk, p["f_full"], p["f_k"], p["th_of"], m, QL_DRAG)
    out["q_ql"] = {ql: fit_run(s_x[run], v[run], k_pk, p["f_full"], p["f_k"], p["th_of"],
                               m, ql)["q"] for ql in QL_BRACKET}
    out.update(circ=p["circ"], grip=p["grip"], L=p["L"],
               p_k_t=float(p["deploy_dc_at"](out["v_t"], 0)), gap=p["gap"],
               t_before=float(p["t0"] - p["t"][run][0]),
               s_lap0=float(p["s_lap"](s_x[run][0])),
               s_lap_pk=float(p["s_lap"](out["s_t"])))
    return out


def cumtrapz(y, s):
    """Cumulative trapezoid integral of y over s, starting at 0."""
    y = np.asarray(y, float)
    return np.concatenate(([0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(s))))


def energy_ols(s, v, g, m, gamma):
    """Work-energy least squares (module docstring): returns (q, se_q, c0, residual
    [J]) of  0.5 m(1+gamma) v^2 - int g ds = c0 - q int v^2 ds."""
    y = 0.5 * m * (1.0 + gamma) * v ** 2 - cumtrapz(g, s)
    X = np.c_[np.ones_like(s), -cumtrapz(v ** 2, s)]
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ c
    n = len(s)
    cov = (r @ r / (n - 2)) * np.linalg.inv(X.T @ X)
    return float(c[1]), float(np.sqrt(cov[1, 1])), float(c[0]), r


def halves(s, v, g, m):
    """C3: q refitted on the first and second half of the fit run (by s);
    (q2 - q1, registered bound = max(2 sqrt(se1^2 + se2^2), C3_FLOOR))."""
    h = len(s) // 2
    q1, e1, _, _ = energy_ols(s[:h], v[:h], g[:h], m, 0.0)
    q2, e2, _, _ = energy_ols(s[h:], v[h:], g[h:], m, 0.0)
    floor = C3_FLOOR if WINDOW == "pass" else C3_FLOOR_LINE
    return q2 - q1, max(2.0 * float(np.hypot(e1, e2)), floor)


def fit_run(s_run, v_run, k_pk, f_full, f_k, th_of, m, q_l):
    """The derivation on one run (pure). s_run unwrapped [m], v_run [m/s], k_pk the
    peak's position; f_full(v) full-legal-deploy drive force [N], f_k(v) its deploy
    share [N]; th_of(s) grade angle [rad]. Fit part = run[: k_pk + 1]."""
    s_fit, v_fit = s_run[: k_pk + 1], v_run[: k_pk + 1]
    th_fit = th_of(s_fit)
    fd = np.array([f_full(x) for x in v_fit])
    fk = np.array([f_k(x) for x in v_fit])

    def g_of(f_drive):
        return (f_drive - C_RR_DEFAULT * normal_load(m, v_fit, th_fit, q_l)
                - m * G_STD * np.sin(th_fit))

    g = g_of(fd)
    q, sig, _, r = energy_ols(s_fit, v_fit, g, m, 0.0)
    q_gam = energy_ols(s_fit, v_fit, g, m, GAMMA_SENS)[0]
    q_eta = {e: energy_ols(s_fit, v_fit, g_of((fd - fk) * (e / ETA_TH) + fk), m, 0.0)[0]
             for e in ETA_SWEEP}                       # F_ICE scales with eta_th
    dstep, dbound = halves(s_fit, v_fit, g, m)

    v_t, s_t = float(v_run[k_pk]), float(s_run[k_pk])
    th_t = float(th_of(s_t))
    q_hi = float(solve_qd(f_full(v_t), m, v_t, th_t, q_l))
    q_lo = float(solve_qd(f_full(v_t) - f_k(v_t), m, v_t, th_t, q_l))

    th_run = th_of(s_run)
    integ = {name: integrate_v(s_run, f_full, m, q_l, th_run, qq, float(v_fit[0]))
             for name, qq in (("q_hat", q), ("q_hi", q_hi), ("q_lo", q_lo))}
    err_fit = float(np.max(np.abs(integ["q_hat"][: k_pk + 1] - v_fit)) * 3.6)
    return dict(n_fit=k_pk + 1, s_run=s_run, v_run=v_run, k_pk=k_pk, s_fit=s_fit, r=r,
                q=q, sig=sig, q_gam=q_gam, q_eta=q_eta, v_t=v_t, s_t=s_t, q_hi=q_hi,
                q_lo=q_lo, fk_t=f_k(v_t), integ=integ, err_fit=err_fit, dstep=dstep,
                dbound=dbound)


def tag(ok, pred=False):
    return "PASS" if ok else ("PREDICTION MISSED" if pred else "FAIL")


def report(res):
    print(f"=== per-circuit drag fit q_d^S (decision 29c)  [{RULE_VERSION}, T2 drive "
          f"force: full legal deploy] ===")
    for key, d in res.items():
        c, g = d["circ"], d["grip"]
        sr = d["s_run"]
        print(f"\n--- {c.name} ---")
        print(f"grip (live): mu {g.mu:.3f} [{g.mu_lo:.3f}, {g.mu_hi:.3f}]  q_l^C {g.q_l:.3f} "
              f"[{g.q_l_lo:.3f}, {g.q_l_hi:.3f}] kg/m  ({g.n} corners, R2 {g.r2:.3f}); "
              f"drag fit uses q_l^C {QL_DRAG:g} (Suzuka's committed fit, decision 29d)")
        when = (f"starts {d['t_before']:.1f} s before the line" if d["t_before"] > 0 else
                f"first sample {-d['t_before']:.2f} s after the line")
        print(f"pass (one continuous run in time, window '{WINDOW}'): lap s {d['s_lap0']:.0f} "
              f"-> peak {d['s_lap_pk']:.0f} m, {when}; fit = "
              f"start -> peak: n {d['n_fit']}, {d['v_run'][0]*3.6:.0f} -> {d['v_t']*3.6:.0f} "
              f"km/h over {sr[d['k_pk']] - sr[0]:.0f} m; after the peak "
              f"{len(sr) - d['k_pk'] - 1} samples to {d['v_run'][-1]*3.6:.0f} km/h")
        print(f">>> q_hat (work-energy LS) = {d['q']:.4f} +- {d['sig']:.4f} (1 sigma) kg/m")
        print(f"    gamma {GAMMA_SENS:g} (ASSUMED) -> {d['q_gam']:.4f};  eta_th sweep: "
              + ", ".join(f"{e:g} -> {q:.4f}" for e, q in d["q_eta"].items()))
        print("    q_l^C bracket (ASSUMED, decision 29e pending): "
              + ", ".join(f"{ql:g} -> {q:.4f}" for ql, q in d["q_ql"].items()))
        print(f"trap at lap s {d['s_lap_pk']:.0f} m, v* {d['v_t']*3.6:.1f} km/h: legal deploy "
              f"{d['p_k_t']:.0f} kW (F_K {d['fk_t']:.0f} N)  ->  q_hi {d['q_hi']:.4f}, "
              f"q_lo (P_K = 0) {d['q_lo']:.4f}")
        ok0 = d["gap"] <= GAP_MAX_S
        print(f"C0 one pass: largest time step in the fit {d['gap']:.2f} <= {GAP_MAX_S:g} s : {tag(ok0)}")
        ok1 = d["n_fit"] >= N_FIT_MIN
        ok2 = d["err_fit"] <= INTEG_TOL_KMH
        ok3 = abs(d["dstep"]) <= d["dbound"]
        da = A1_DV_KMH / (d["v_t"] * 3.6) * 3.0          # trap: q ~ P/v^3, v* quantised
        okA = (d["q_lo"] * (1 - da) - 2 * d["sig"] <= d["q"]
               <= d["q_hi"] * (1 + da) + 2 * d["sig"])
        print(f"C1 n_fit {d['n_fit']} >= {N_FIT_MIN}                         : {tag(ok1)}")
        print(f"C2 forward-integration error {d['err_fit']:.2f} <= {INTEG_TOL_KMH:g} km/h : {tag(ok2)}")
        print(f"C3 halves q2 - q1 {d['dstep']:+.4f}, |.| <= {d['dbound']:.4f} kg/m : {tag(ok3)}")
        print(f"A1 q_lo(1-da)-2s {d['q_lo']*(1-da) - 2*d['sig']:.4f} <= q_hat <= "
              f"q_hi(1+da)+2s {d['q_hi']*(1+da) + 2*d['sig']:.4f} : {tag(okA, True)}")
    print()
    if "monza" in res:
        qm = res["monza"]["q"]
        print(f"P1 Monza q_hat {qm:.4f} in {P1_BAND}          : "
              f"{tag(P1_BAND[0] <= qm <= P1_BAND[1], True)}")
    if "suzuka" in res:
        qs = res["suzuka"]["q"]
        print(f"P2 Suzuka |q_hat - {SUZUKA_QD}| = {abs(qs - SUZUKA_QD):.4f} <= {P2_TOL}  : "
              f"{tag(abs(qs - SUZUKA_QD) <= P2_TOL, True)}")
    if {"monza", "suzuka"} <= set(res):
        print(f"P3 Monza {res['monza']['q']:.4f} < Suzuka {res['suzuka']['q']:.4f}     : "
              f"{tag(res['monza']['q'] < res['suzuka']['q'], True)}")


def make_figures(res):
    import matplotlib.pyplot as plt
    keys = list(res)
    fig, axs = plt.subplots(1, len(keys), figsize=(5.6 * len(keys), 4.4), squeeze=False)
    for ax, key in zip(axs[0], keys):
        d = res[key]
        x = d["s_fit"] - d["s_fit"][0]
        h = len(x) // 2
        ax.axhline(0, color="0.5", lw=1)
        ax.plot(x, d["r"] / 1e3, "o-", ms=4, lw=0.8, label="residual (work-energy) [kJ]")
        ax.axvspan(x[0], x[h - 1], color="tab:blue", alpha=0.08, label="first half")
        ax.axvspan(x[h], x[-1], color="tab:orange", alpha=0.08, label="second half")
        ax.set_xlabel("distance along the fit run (start -> peak) [m]")
        ax.set_ylabel("residual energy [kJ]")
        ax.set_title(f"{d['circ'].name}: q_hat {d['q']:.3f} kg/m; halves q2-q1 "
                     f"{d['dstep']:+.4f} (bound {d['dbound']:.4f})", fontsize=9)
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
    fig.suptitle(f"Work-energy drag fit residuals (fit run: start -> peak) [{RULE_VERSION}]")
    fig.tight_layout()
    fig.savefig(HERE / "fit_drag_circuit_validation.png", dpi=130)
    plt.close(fig)

    fig, axs = plt.subplots(1, len(keys), figsize=(5.6 * len(keys), 4.4), squeeze=False)
    for ax, key in zip(axs[0], keys):
        d = res[key]
        sr = d["s_run"] - d["s_run"][0]
        k = d["k_pk"]
        ax.plot(sr[: k + 1], d["v_run"][: k + 1] * 3.6, "k.", ms=6, label="measured, fit part")
        ax.plot(sr[k + 1:], d["v_run"][k + 1:] * 3.6, "x", color="tab:red", ms=6,
                label="measured, after the peak (not fitted)")
        for name, ls in (("q_hat", "-"), ("q_hi", "--"), ("q_lo", ":")):
            qv = d["q"] if name == "q_hat" else d[name]
            ax.plot(sr, d["integ"][name] * 3.6, ls, label=f"model full deploy, {name} {qv:.3f}")
        ax.axvline(sr[k], color="0.6", lw=1)
        ax.set_xlabel("distance along the pass [m]")
        ax.set_ylabel("speed [km/h]")
        ax.set_title(f"{d['circ'].name}: one pass from lap s {d['s_lap0']:.0f} m")
        ax.legend(fontsize=7)
        ax.grid(alpha=0.3)
    fig.suptitle("Fastest straight: forward-integrated fits vs measured (T2 = full legal deploy)")
    fig.tight_layout()
    fig.savefig(HERE / "fit_drag_circuit_engineering.png", dpi=130)
    plt.close(fig)


def main():
    res = {k: fit_circuit(k) for k in CIRCUITS}
    report(res)
    make_figures(res)
    print("\nfigures: scripts/fit_drag_circuit_{validation,engineering}.png")


if __name__ == "__main__":
    main()