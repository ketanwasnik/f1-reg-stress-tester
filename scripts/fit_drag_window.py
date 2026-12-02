# scripts/fit_drag_window.py
"""Drag group q_d^S on the windows where full deploy is credible; the trap as a check.

Fits each registered circuit (Suzuka, Monza) on the 2026 qualifying fastest lap. Rule version of the drive force: R26 (the
car the data was driven under). Prints the value; it is NOT written to
world/circuits.py by this script.

Why a new fit. With A2 withdrawn, R26 qualifying runs on C5.2.8 ii:
350 kW up to 337.5 km/h. The v10 trap fit (fit_gate1_drag.py) closes q_d by assuming
full legal deploy AT the top-speed point, which under curve ii is a much stronger
premise, and the one the evidence goes against: the v19 T2 optimum super-clips at the
ends of straights, real 2026 qualifying laps clip there, and the Monza implied-deploy
run (decision 29f) found deploy held before the line. Below the C5.2.8 i knee both
curves give the C5.2.7 cap, so a fit there does not depend on the A2 question and
stays clear of the end-of-straight clipping.

DERIVATION
Arc-length EOM on a straight on power (physics/eom.py; Milliken & Milliken, RCVD
Ch. 2):  m(1+gamma) v dv/ds = F_drive(v) - q_d v^2 - c_rr (m g cos th + q_l v^2)
                                - m g sin th.
Work-energy form on run k (fit_drag_circuit.py derivation; no derivative of the
measured speed), with g(s) = F_drive(v) - c_rr N - m g sin th at the measured v:
    0.5 m(1+gamma) v(s)^2 - int_{s_k0}^{s} g ds  =  c_k - q_d int_{s_k0}^{s} v^2 ds
Pooled over K runs: OLS with one intercept c_k per run and one shared q_d
(fixed-effects regression; Draper & Smith, Applied Regression Analysis, 3rd ed.,
Ch. 1-2, 14), sigma_q from the OLS covariance with n - K - 1 degrees of freedom.
F_drive = ICE + P_K = C5.2.7 cap. Premise: the car deploys the cap while it
accelerates through the window (below the knee, the cap under both readings).

WINDOW (per sample; v10 knobs from fit_gate1_drag_accel, kept):
  inside the timed lap [line, line + lap_duration] (no preparation-lap samples:
  decision 29f), held-value samples excluded (plot_gate1_qss.held_value_mask),
  throttle >= THR_MIN, brake <= BRK_MAX, |kappa| <= KAPPA_MAX,
  V_FIT_FLOOR <= v <= v_knee. v_knee = the highest speed at which both R26 quali
  readings (C5.2.8 i and ii, clipped by C5.2.7) give the full cap: 290 km/h, read
  from the rulebook (knee_kmh), not typed.
A run = consecutive window samples in time; it ends at its speed maximum (a run
that stops accelerating is not used past its peak); runs with fewer than N_RUN_MIN
samples are dropped (listed by the probe).

TRAP BRACKET (the check, fit_drag_circuit / fit_gate1_drag.solve_qd): at the
on-power speed maximum of the timed lap (s*, v*),
    q(P) = [F_ICE(v*) + F_K(v*; P) - c_rr N* - m g sin th*] / v*^2,
    q_lo: P = 0 (fully clipped),  q_hi: P = the curve-ii legal deploy at v*.
Implied deploy share at the trap from the fitted q:
    r = [q v*^2 + c_rr N* + m g sin th* - F_ICE(v*)] / F_K,max(v*),
    se_r = sigma_q v*^2 / F_K,max(v*).

MODES
  probe   data only, no fit: every run's samples, speed range, largest time step, and
          the trap. Run FIRST; N_FIT_MIN and C3_FLOOR are registered from its counts
          and from the synthetic design sweep (design) BEFORE the fit runs.
  design_sweep() synthetic runs with the probe's
          structure: bias and the clean-data maximum of the C3 halves difference
          -> C3_FLOOR.
  fit     refuses to run until N_FIT_MIN and C3_FLOOR are registered.

CHECKS (PASS / FAIL), registered with N_FIT_MIN / C3_FLOOR
  C0  every run: largest time step <= GAP_MAX_S
  C1  n_fit >= N_FIT_MIN over >= 1 run; and A2-independence: q under curve i ==
      q under curve ii (structural, every window sample at the cap in both)
  C2  forward integration of the fit over each run within INTEG_TOL_KMH (2.0 km/h,
      v10; integer-km/h noise alone reached ~2.5 km/h on clean synthetic runs)
  C3  halves: q refitted on the first and second half of every run (pooled, one
      intercept per half-run); |q2 - q1| <= max(2 sqrt(se1^2 + se2^2), C3_FLOOR)
  C4  trap containment: q_lo(1-da) - 2 sigma <= q_hat <= q_hi(1+da) + 2 sigma,
      da = 3 * 0.5 km/h / v* (integer-km/h trap speed, fit_drag_circuit A1)
PREDICTIONS (PASS / PREDICTION MISSED), registered with the checks
  P1  Suzuka: the car is not at full curve-ii deploy at the trap: q_hat + 2 sigma < q_hi
  P2  Monza: the same
  P3  Monza q_hat < Suzuka q_hat (low-drag package)
  P4  q_hat in P4_BAND per circuit (basis: the not-adopted whole-run acceleration fits
      gave Suzuka 0.57-0.59, Monza 0.377; a different window, so a loose band)
STOP RULE (registered): ONE fit run per circuit. Any of C0-C4 FAIL -> that circuit
falls back to decision 33 (b): q_d carried as the trap bracket [q_lo, q_hi] (fast /
slow worlds). A PREDICTION MISSED never triggers the fallback. No knob changes after
the probe.

Sensitivities (reported, not checks): gamma GAMMA_SENS (ASSUMED), eta_th ETA_SWEEP
(ASSUMED; F_ICE proportional to eta_th), q_l^C QL_BRACKET (decision 29d/29e basis).
Identifiability limit (29f): a tow inside a run raises the measured acceleration like
extra deploy; not separable from OpenF1.

FIGURES
  fit_drag_window_validation.png   work-energy residual per run, halves marked
  fit_drag_window_engineering.png  each run: measured vs forward-integrated at
                                   q_hat; the trap bracket with q_hat and r

PROBE RECORD (data only, no fit)
  Suzuka: 6 samples in 2 runs of 3 (lap s 22-50 m, 272 -> 289 km/h; 2649-2684 m,
    252 -> 257 km/h); 3 single samples dropped (1821, 2109, 3643 m). Trap 321.0 km/h
    at 321 m, curve-ii deploy 350 kW.
  Monza: 35 samples in 4 runs: 1149-1266 m n 7 (256 -> 288 km/h, 1.60 s); 2977-3082 m
    n 6 (258 -> 290, 1.40 s); 4145-4263 m n 7 (268 -> 289, 1.48 s); 5426-5716 m n 15
    (263 -> 288, 3.76 s); largest step 0.40 s; no repeated speeds. Trap 342.0 km/h at
    431 m, curve-ii deploy 260 kW.

REGISTRATION (after the probe, BEFORE the fit)
  N_FIT_MIN = 8 (kept from fit_drag_circuit, not chosen from the counts).
  C3_FLOOR = 0.102 kg/m: the maximum |q2 - q1| over 240 clean synthetic runs with
    Monza's layout (design_sweep: q 0.36 / 0.40 / 0.45 / 0.55 x ICE 380 / 420 kW x 3
    phases x 10 seeds, integer km/h + -0.6 km/h noise; each run n samples from its
    probe v0 to v1). Same sweep: bias median +0.39 %, max 7.1 %; C2 error median
    1.38, p95 1.77, max 2.01 km/h (C2 tolerance kept at 2.0, with the known
    noise caveat); 91.7 % of fits within 2 sigma of the truth (sigma slightly
    optimistic: disclosed with any adopted value). A deploy cut inside the window
    (150 kW above 270, 250 kW above 275, 0 above 280 km/h) is flagged by C3 or C2 in
    20 / 20 synthetic fits each (q biased +31 % to +115 %).
  Suzuka: C1 cannot pass (6 < 8) and C3 has no run of >= 4 samples, so the stop rule
    already sends Suzuka to decision 33 (b) (trap bracket). The fit is still run once
    for the record; its q_hat and P1 / P4 are reported, not evidence.
  Noted from the probe, before the fit (no window change: no post-hoc choice): Monza
    run 3 (5426-5716 m, Parabolica exit to the line, the END of the timed lap) gains
    25 km/h in 3.76 s; runs 0-2 gain 21-32 km/h in 1.40-1.60 s. A car short of energy
    at the end of the lap would break the full-deploy premise there.
  P5 (registered): Monza run 3 has the largest per-run C2 error.

RUN RECORD (data/fit_drag_window_fit.txt). ONE run, as registered.
  Suzuka: n 6 in 2 runs. q_hat 0.5616 +- 0.5911 (no information: 6 samples, 3
    parameters). Trap v* 321.0 km/h, curve-ii deploy 350 kW: q_lo 0.4798, q_hi 0.9347.
    C0 PASS (0.28 s), C1 FAIL (6 < 8), C2 FAIL (7.64 / 8.99 km/h), C3 FAIL (no run of
    >= 4), C4 PASS (bounds -0.70 / 2.12, sigma-dominated). P1 PREDICTION MISSED,
    P4 PASS: both on a fit that carries no information, so not evidence (as
    registered).
    OUTCOME: FALLBACK to decision 33 (b): q_d^S carried as [0.4798, 0.9347] kg/m.
  Monza: n 35 in 4 runs. q_hat 1.1112 +- 0.0345 (gamma 0.05: 1.094; eta_th 0.42 /
    0.48: 1.059 / 1.163; q_l 1.66: 1.131). Trap v* 342.0 km/h, curve-ii deploy 260 kW:
    q_lo 0.3586, q_hi 0.6380; implied share r = 2.69 +- 0.12 (unphysical: the q_hat
    car would need 2.7x the legal deploy to hold the measured top speed).
    C0 PASS (0.40 s), C1 PASS (35; q(i) == q(ii), A2-independent as built), C2 FAIL
    (11.85 / 13.94 / 5.88 / 7.22 km/h), C3 FAIL (q2 - q1 -0.1985 > 0.1640), C4 FAIL
    (q_hat above the trap bracket's 0.7098 bound). P2, P4, P5 PREDICTION MISSED
    (worst C2 run is run 1, not run 3). P3 PREDICTION MISSED (Monza 1.11 > Suzuka
    0.56; Suzuka's value is not evidence).
    OUTCOME: FALLBACK to decision 33 (b): q_d^S carried as [0.3586, 0.6380] kg/m.
  Reading (figures; inferred, not tested). Every Monza run accelerates far below a
    full-power car at any q_d in the trap bracket: runs 0-2 gain 21-32 km/h in about
    1.5 s (about 5-6 m/s^2), run 3 gains 25 km/h in 3.8 s (about 1.8 m/s^2); the
    model at full power and q_d 0.4-0.6 gives about 8-9 m/s^2 at 270 km/h. One
    shared q_d cannot fit both groups (runs 0-2 residuals rise, run 3 falls), so the
    fit lands at 1.11, outside the physical range. The shortfall is about 250 kW at
    the wheel: either the MGU-K is not deploying in the 250-290 km/h window at Monza
    (an energy-limited lap; Monza's 2026 qualifying recharge limit was reported at
    5 MJ) or the ICE model (eta_th 0.45, ASSUMED) overstates power, or both. OpenF1
    cannot separate them. The full-deploy premise therefore fails at Monza even below
    the knee; the window method is closed for both circuits (stop rule).
  Consequence for the bracket (disclosed with it): q_lo assumes the ICE at the
    model's full power at the trap; if the ICE model overstates power, q_lo and q_hi
    both read high (F_ICE is proportional to eta_th).
  Estimate registered before the fit (decision 33 message): the curve-ii trap moves
    q_hi up by about 0.14-0.20 kg/m at Suzuka (310-320 km/h). Measured: 0.733 ->
    0.9347 (+0.20, at the top of the range); Monza 0.4232 -> 0.6380.

Run (repo root):
  .venv\\Scripts\\python scripts\\fit_drag_window.py probe > data\\fit_drag_window_probe.txt 2>&1
  .venv\\Scripts\\python scripts\\fit_drag_window.py fit > data\\fit_drag_window_fit.txt 2>&1
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fit_drag_circuit import QL_BRACKET, QL_DRAG, cumtrapz             # noqa: E402
from fit_gate1_drag import solve_qd                                    # noqa: E402
from fit_gate1_drag_accel import (BRK_MAX, INTEG_TOL_KMH, KAPPA_MAX,   # noqa: E402
                                  THR_MIN, V_FIT_FLOOR, integrate_v, make_drive)

from stresstest.physics import powertrain as pt                        # noqa: E402
from stresstest.physics.eom import C_RR_DEFAULT                        # noqa: E402
from stresstest.physics.grip import G_STD, normal_load                 # noqa: E402

HERE = Path(__file__).resolve().parent
CIRCUITS = ("suzuka", "monza")
GAP_MAX_S = 1.0                  # C0 (fit_drag_circuit, kept)
N_RUN_MIN = 3                    # a run's intercept + at least two increments
GAMMA_SENS = 0.05                # ASSUMED (no public F1 rotating inertia)
ETA_SWEEP = (0.42, 0.45, 0.48)   # ASSUMED (powertrain.py ETA_TH sweep)
A1_DV_KMH = 0.5                  # half the 1 km/h OpenF1 speed quantum
KNEE_STEP_KMH = 0.01             # knee_kmh search step
# ---- registered AFTER the probe, BEFORE the fit (docstring: REGISTRATION) ----
N_FIT_MIN = 8                    # fit_drag_circuit's value, kept (not set from counts)
C3_FLOOR = 0.102                 # kg/m; DERIVED: max |q2 - q1| over 240 clean
                                 # synthetic runs with Monza's probe layout
P4_BAND = {"suzuka": (0.50, 0.70), "monza": (0.33, 0.43)}


# ----------------------------------------------------------------- kernel -------
def knee_kmh(rb, readings=("overtake_inactive", "overtake_active")):
    """Highest speed [km/h] below which every named C5.2.8 reading, clipped by C5.2.7,
    equals the C5.2.7 cap. R26: 290 (1800 - 5 v = 350)."""
    cap = float(rb.values["C5.2.7"].value)
    modes = rb.values["C5.2.8"].value
    v = np.arange(0.0, 400.0 + KNEE_STEP_KMH, KNEE_STEP_KMH)
    full = np.ones_like(v, bool)
    for key in readings:
        full &= np.isclose(pt.mguk_deploy_dc(v, modes[key], cap), cap, rtol=0, atol=1e-9)
    if not full[0] or full.all():
        raise ValueError("the readings do not share one cap plateau from 0 km/h")
    k = int(np.argmin(full))         # first speed that is NOT at the cap
    return float(v[k - 1])           # the last speed that is


def window_mask(v_ms, thr, brk, kap, bad, in_lap, v_lo_ms, v_hi_ms):
    """Per-sample window (module docstring)."""
    v = np.asarray(v_ms, float)
    return ((~np.asarray(bad, bool)) & np.asarray(in_lap, bool)
            & (np.asarray(thr, float) >= THR_MIN) & (np.asarray(brk, float) <= BRK_MAX)
            & (np.abs(np.asarray(kap, float)) <= KAPPA_MAX)
            & (v >= v_lo_ms) & (v <= v_hi_ms))


def split_runs(mask, v, n_min=N_RUN_MIN):
    """Consecutive True samples (time order) -> runs, each cut at its speed maximum.
    Returns (kept runs, dropped runs) as lists of index arrays."""
    mask = np.asarray(mask, bool)
    v = np.asarray(v, float)
    runs, a = [], None
    for i, ok in enumerate(np.append(mask, False)):
        if ok and a is None:
            a = i
        elif not ok and a is not None:
            idx = np.arange(a, i)
            runs.append(idx[: int(np.argmax(v[idx])) + 1])
            a = None
    kept = [r for r in runs if len(r) >= n_min]
    dropped = [r for r in runs if len(r) < n_min]
    return kept, dropped


def pooled_ols(runs, m, gamma=0.0):
    """Work-energy LS with one intercept per run and one shared q.
    runs: list of (s, v, g) arrays (s [m] increasing along the run, v [m/s], g [N]).
    Returns (q, se_q, intercepts, residuals per run [J])."""
    K = len(runs)
    ys, cols, xq = [], [], []
    for k, (s, v, g) in enumerate(runs):
        s, v, g = (np.asarray(a, float) for a in (s, v, g))
        ys.append(0.5 * m * (1.0 + gamma) * v ** 2 - cumtrapz(g, s))
        d = np.zeros((len(s), K))
        d[:, k] = 1.0
        cols.append(d)
        xq.append(-cumtrapz(v ** 2, s))
    y = np.concatenate(ys)
    X = np.c_[np.vstack(cols), np.concatenate(xq)]
    n, p = X.shape
    if n <= p:
        raise ValueError(f"{n} samples for {p} parameters: no degrees of freedom")
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ c
    cov = (r @ r / (n - p)) * np.linalg.inv(X.T @ X)
    out, a = [], 0
    for s, _, _ in runs:
        out.append(r[a: a + len(s)])
        a += len(s)
    return float(c[-1]), float(np.sqrt(cov[-1, -1])), c[:-1], out


def halves(runs, m, floor):
    """C3: q on the first and second half of every run (runs of >= 4 samples, so
    each half-run has >= 2). Returns (q2 - q1, bound, number of runs used)."""
    use = [(s, v, g) for s, v, g in runs if len(s) >= 4]
    if not use:
        return float("nan"), float("nan"), 0
    first = [(s[: len(s) // 2], v[: len(s) // 2], g[: len(s) // 2]) for s, v, g in use]
    second = [(s[len(s) // 2:], v[len(s) // 2:], g[len(s) // 2:]) for s, v, g in use]
    try:
        q1, e1, _, _ = pooled_ols(first, m)
        q2, e2, _, _ = pooled_ols(second, m)
    except ValueError:
        return float("nan"), float("nan"), len(use)
    return q2 - q1, max(2.0 * float(np.hypot(e1, e2)), floor), len(use)


def g_force(f_drive, v, th, m, q_l):
    """g(s) of the derivation at the measured speed [N]."""
    v = np.asarray(v, float)
    th = np.asarray(th, float)
    fd = np.array([f_drive(x) for x in v])
    return fd - C_RR_DEFAULT * normal_load(m, v, th, q_l) - m * G_STD * np.sin(th)


def trap_bracket(f_full, f_k, m, v_t, th_t, q_l):
    """(q_lo, q_hi) at the trap: P_K = 0 and the legal (curve ii) deploy."""
    q_hi = float(solve_qd(f_full(v_t), m, v_t, th_t, q_l))
    q_lo = float(solve_qd(f_full(v_t) - f_k(v_t), m, v_t, th_t, q_l))
    return q_lo, q_hi


def implied_share(q, sig, f_full, f_k, m, v_t, th_t, q_l):
    """(r, se_r): implied deploy share of the legal deploy at the trap."""
    fk = float(f_k(v_t))
    if fk <= 0.0:
        return float("nan"), float("nan")
    f_ice = float(f_full(v_t)) - fk
    res = (q * v_t ** 2 + C_RR_DEFAULT * float(normal_load(m, v_t, th_t, q_l))
           + m * G_STD * np.sin(th_t))
    return (res - f_ice) / fk, sig * v_t ** 2 / fk


def c4_ok(q, sig, q_lo, q_hi, v_t):
    da = 3.0 * A1_DV_KMH / (v_t * 3.6)
    lo, hi = q_lo * (1 - da) - 2 * sig, q_hi * (1 + da) + 2 * sig
    return lo <= q <= hi, lo, hi


def fit_runs(runs_raw, m, q_l, f_drive, th_of):
    """The full fit on runs_raw = [(t, s, v)] (time order). Returns a dict."""
    runs = [(s, v, g_force(f_drive, v, th_of(s), m, q_l)) for _, s, v in runs_raw]
    q, sig, c, res = pooled_ols(runs, m)
    q_gam = pooled_ols(runs, m, GAMMA_SENS)[0]
    integ, err = [], []
    for (_, s, v) in runs_raw:
        vi = integrate_v(np.asarray(s, float), f_drive, m, q_l, th_of(s), q, float(v[0]))
        integ.append(vi)
        err.append(float(np.max(np.abs(vi - v)) * 3.6))
    return dict(q=q, sig=sig, q_gam=q_gam, res=res, integ=integ, err=err,
                n=int(sum(len(s) for _, s, _ in runs_raw)), K=len(runs_raw), runs=runs)


# ----------------------------------------------------------------- data ---------
def load_circuit(key):
    """Timed fastest lap of a circuit -> time-ordered samples, closures, trap."""
    from plot_gate1_qss import (ETA_TH, RULE_VERSION, build_gears, build_world,
                                held_value_mask, make_closures)
    from stresstest.physics.mass import min_mass
    from stresstest.rulebook.loader import load_rulebook
    from stresstest.world.align import align_car_data
    from stresstest.world.circuits import get_circuit
    from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy
    circ = get_circuit(key)
    trace = load_fastest_lap_xy(circ.year, circ.country, circ.session,
                                circuit=circ.openf1_short)
    car = load_car_data(circ.year, circ.country, circ.session, circuit=circ.openf1_short)
    rb = load_rulebook(RULE_VERSION)
    m = min_mass("qualifying")
    world = build_world(trace)
    ax = align_car_data(trace, car)
    sched, _ = build_gears(car, trace)
    drive_force_at, deploy_dc_at = make_closures(rb, sched)
    L = world["lap_length"]
    o = np.argsort(ax.t_abs, kind="stable")
    t = np.asarray(ax.t_abs, float)[o]
    s = np.asarray(ax.s, float)[o]
    v = np.asarray(ax.speed, float)[o]
    thr = np.asarray(ax.throttle, float)[o]
    brk = np.asarray(ax.brake, float)[o]
    bad = held_value_mask(v)
    t0 = trace.t_lap_start
    in_lap = (t >= t0) & (t <= t0 + trace.lap_duration)
    kap = np.interp(s, world["s_raw"], world["kappa_on_raw"], period=L)

    def th_of(x):
        return np.interp(np.asarray(x, float), world["s_raw"], world["theta_raw"], period=L)

    def f_full(x):
        return float(drive_force_at(x, 0))

    def f_k(x):
        return float(pt.drive_force(x, 0.0, deploy_dc_at(x, 0)))

    v_knee = knee_kmh(rb)
    mask = window_mask(v, thr, brk, kap, bad, in_lap, V_FIT_FLOOR, v_knee / 3.6)
    kept, dropped = split_runs(mask, v)
    # trap: on-power speed maximum of the timed lap (fit_gate1_drag / fit_drag_circuit)
    onp = (~bad) & in_lap & (thr >= THR_MIN) & (brk <= BRK_MAX)
    i_t = int(np.argmax(np.where(onp, v, -np.inf)))
    return dict(circ=circ, rb=rb, m=m, t=t, s=s, v=v, kept=kept, dropped=dropped,
                th_of=th_of, f_full=f_full, f_k=f_k, v_knee=v_knee, L=L, sched=sched,
                eta_th=ETA_TH, v_t=float(v[i_t]), s_t=float(s[i_t]),
                th_t=float(th_of(s[i_t])), p_k_t=float(deploy_dc_at(v[i_t], 0)),
                make_drive=lambda curve: make_drive(rb, sched, curve))


def runs_raw(d):
    return [(d["t"][r], d["s"][r], d["v"][r]) for r in d["kept"]]


# ----------------------------------------------------------------- modes --------
def probe(keys):
    print("=== fit_drag_window PROBE (decision 33 (c)): data only, NO fit ===")
    for key in keys:
        d = load_circuit(key)
        print(f"\n--- {d['circ'].name}: m {d['m']:g} kg, window "
              f"{V_FIT_FLOOR*3.6:.0f} <= v <= {d['v_knee']:.2f} km/h (knee from the "
              f"rulebook) ---")
        n_tot = 0
        for j, r in enumerate(d["kept"]):
            tt, ss, vv = d["t"][r], d["s"][r], d["v"][r]
            gap = float(np.max(np.diff(tt))) if len(r) > 1 else float("nan")
            n_tot += len(r)
            print(f"  run {j}: lap s {ss[0]:6.0f} -> {ss[-1]:6.0f} m  n {len(r):3d}  "
                  f"{vv[0]*3.6:5.1f} -> {vv[-1]*3.6:5.1f} km/h  "
                  f"{tt[-1]-tt[0]:4.2f} s  max step {gap:4.2f} s  "
                  f"repeated speeds {int(np.sum(np.diff(np.round(vv*3.6)) == 0))}")
        for r in d["dropped"]:
            print(f"  dropped (< {N_RUN_MIN} samples): lap s {d['s'][r][0]:6.0f} m, "
                  f"n {len(r)}, {d['v'][r][0]*3.6:5.1f} km/h")
        print(f"  TOTAL: {n_tot} samples in {len(d['kept'])} runs")
        print(f"  trap: lap s {d['s_t']:.0f} m, v* {d['v_t']*3.6:.1f} km/h, legal "
              f"curve-ii deploy {d['p_k_t']:.0f} kW")


def run_time(q, v0, v1, f_full, m, q_l=QL_DRAG, h=0.005):
    """Time [s] for the synthetic car to accelerate from v0 to v1 [m/s]."""
    v, t = v0, 0.0
    while v < v1:
        a = (f_full(v) - q * v ** 2 - C_RR_DEFAULT * float(normal_load(m, v, 0.0, q_l))) / m
        if a <= 0.0:
            raise ValueError("the synthetic car cannot reach v1")
        v, t = v + h * a, t + h
    return t


def design_sweep(structure, q_true=(0.36, 0.55, 0.73), ice_kw=(380.0, 420.0),
                 phases=3, noise_kmh=0.6, seed=0, m=772.0):
    """Synthetic runs with a probe's structure [(v0_kmh, v1_kmh, n)]: each run holds n
    samples spread evenly in time from v0 to v1 for the synthetic car, theta = 0,
    constant ICE power, the C5.2.7 350 kW cap; integer km/h + uniform noise. Returns
    rows of (q_true, ice_kw, phase, q_hat, rel_bias, |q2 - q1|, max C2 error km/h,
    |q_hat - q_true| / sigma)."""
    rng = np.random.default_rng(seed)
    rows = []
    for q in q_true:
        for ice in ice_kw:
            def f_full(v, ice=ice):
                return float(pt.drive_force(v, ice * 1e3, 350.0))
            for ph in range(phases):
                raw = []
                for v0_kmh, v1_kmh, n in structure:
                    dt = run_time(q, v0_kmh / 3.6, v1_kmh / 3.6, f_full, m) / (n - 1)
                    raw.append(synth_run(q, v0_kmh / 3.6, n, dt, ph / phases * dt,
                                         f_full, m, noise_kmh, rng))
                th0 = lambda x: np.zeros_like(np.asarray(x, float))  # noqa: E731
                f = fit_runs(raw, m, QL_DRAG, f_full, th0)
                dq, _, _ = halves(f["runs"], m, 0.0)
                rows.append((q, ice, ph, f["q"], f["q"] / q - 1.0, abs(dq), max(f["err"]),
                             abs(f["q"] - q) / f["sig"]))
    return rows


def synth_run(q, v0, n, dt, phase, f_full, m, noise_kmh, rng, h=0.005, q_l=QL_DRAG):
    """One synthetic on-power run: v(t), s(t) by RK2 on the EOM, sampled every dt
    from phase; speed rounded to integer km/h plus uniform +-noise_kmh."""
    ts = phase + dt * np.arange(n)

    def acc(vv):
        return (f_full(vv) - q * vv ** 2
                - C_RR_DEFAULT * float(normal_load(m, vv, 0.0, q_l))) / m

    tg = np.arange(0.0, ts[-1] + 2 * h, h)
    vg, sg = np.empty_like(tg), np.empty_like(tg)
    vg[0], sg[0] = v0, 0.0
    for i in range(len(tg) - 1):                       # RK2 (midpoint) in time
        vm = vg[i] + 0.5 * h * acc(vg[i])
        vg[i + 1] = vg[i] + h * acc(vm)
        sg[i + 1] = sg[i] + h * vm
    v_true = np.interp(ts, tg, vg)
    s_true = np.interp(ts, tg, sg)
    vk = np.round(v_true * 3.6) + rng.uniform(-noise_kmh, noise_kmh, n)
    return ts, s_true, vk / 3.6


def tag(ok, pred=False):
    return "PASS" if ok else ("PREDICTION MISSED" if pred else "FAIL")


def fit(keys):
    if N_FIT_MIN is None or C3_FLOOR is None:
        raise SystemExit("N_FIT_MIN / C3_FLOOR not registered: run 'probe' first and "
                         "register them from its counts and the design sweep")
    out = {}
    print(f"=== fit_drag_window FIT (decision 33 (c)) ===")
    for key in keys:
        d = load_circuit(key)
        raw = runs_raw(d)
        m, th_of = d["m"], d["th_of"]
        q_lo, q_hi = trap_bracket(d["f_full"], d["f_k"], m, d["v_t"], d["th_t"], QL_DRAG)
        if not raw:                          # nothing to fit: C1 fails, stop rule applies
            print(f"\n--- {d['circ'].name}: no run in the window ---")
            print(f"C1 n 0 >= {N_FIT_MIN} : FAIL")
            print(f"OUTCOME (stop rule): FALLBACK to decision 33 (b): trap bracket "
                  f"[{q_lo:.4f}, {q_hi:.4f}]")
            continue
        f = fit_runs(raw, m, QL_DRAG, d["f_full"], th_of)
        # A2-independence: the same fit under each R26 quali reading
        q_rd = {c: fit_runs(raw, m, QL_DRAG, d["make_drive"](c), th_of)["q"]
                for c in ("overtake_inactive", "overtake_active")}
        q_eta = {}
        for e in ETA_SWEEP:
            def f_e(x, e=e):
                fk = d["f_k"](x)
                return (d["f_full"](x) - fk) * (e / d["eta_th"]) + fk
            q_eta[e] = fit_runs(raw, m, QL_DRAG, f_e, th_of)["q"]
        q_ql = {ql: fit_runs(raw, m, ql, d["f_full"], th_of)["q"] for ql in QL_BRACKET}
        dq, bound, n_h = halves(f["runs"], m, C3_FLOOR)
        r, se_r = implied_share(f["q"], f["sig"], d["f_full"], d["f_k"], m, d["v_t"],
                                d["th_t"], QL_DRAG)
        gaps = [float(np.max(np.diff(tt))) for tt, _, _ in raw if len(tt) > 1]
        ok0 = bool(gaps) and max(gaps) <= GAP_MAX_S
        ok1 = (f["n"] >= N_FIT_MIN and f["K"] >= 1
               and abs(q_rd["overtake_inactive"] - q_rd["overtake_active"]) <= 1e-9)
        ok2 = max(f["err"]) <= INTEG_TOL_KMH
        ok3 = bool(np.isfinite(dq)) and abs(dq) <= bound
        ok4, lo4, hi4 = c4_ok(f["q"], f["sig"], q_lo, q_hi, d["v_t"])
        adopt = ok0 and ok1 and ok2 and ok3 and ok4
        print(f"\n--- {d['circ'].name}: {f['n']} samples in {f['K']} runs, m {m:g} kg, "
              f"q_l^C {QL_DRAG:g} ---")
        print(f">>> q_hat = {f['q']:.4f} +- {f['sig']:.4f} (1 sigma) kg/m")
        print(f"    gamma {GAMMA_SENS:g} -> {f['q_gam']:.4f}; eta_th "
              + ", ".join(f"{e:g} -> {q:.4f}" for e, q in q_eta.items())
              + "; q_l^C " + ", ".join(f"{ql:g} -> {q:.4f}" for ql, q in q_ql.items()))
        print(f"trap: lap s {d['s_t']:.0f} m, v* {d['v_t']*3.6:.1f} km/h, legal deploy "
              f"{d['p_k_t']:.0f} kW -> q_lo {q_lo:.4f}, q_hi {q_hi:.4f}; implied share "
              f"r = {r:.2f} +- {se_r:.2f}")
        print(f"C0 largest step {max(gaps) if gaps else float('nan'):.2f} <= {GAP_MAX_S:g} s : {tag(ok0)}")
        print(f"C1 n {f['n']} >= {N_FIT_MIN}; q(i) {q_rd['overtake_inactive']:.6f} == "
              f"q(ii) {q_rd['overtake_active']:.6f} : {tag(ok1)}")
        print(f"C2 forward integration worst run {max(f['err']):.2f} <= {INTEG_TOL_KMH:g} km/h "
              f"(per run: {', '.join(f'{e:.2f}' for e in f['err'])}) : {tag(ok2)}")
        print(f"C3 halves ({n_h} runs) q2 - q1 {dq:+.4f}, |.| <= {bound:.4f} : {tag(ok3)}")
        print(f"C4 {lo4:.4f} <= q_hat <= {hi4:.4f} : {tag(ok4)}")
        p_full = f["q"] + 2 * f["sig"] < q_hi
        b = P4_BAND[key]
        pn = "P1" if key == "suzuka" else "P2"
        print(f"{pn} not at full curve-ii deploy at the trap (q_hat + 2s "
              f"{f['q'] + 2*f['sig']:.4f} < q_hi {q_hi:.4f}) : {tag(p_full, True)}")
        print(f"P4 q_hat in {b} : {tag(b[0] <= f['q'] <= b[1], True)}")
        if key == "monza":
            worst = int(np.argmax(f["err"]))
            print(f"P5 run 3 has the largest C2 error (worst: run {worst}) : "
                  f"{tag(worst == 3 and len(f['err']) == 4, True)}")
        print(f"OUTCOME (stop rule): " + (f"ADOPT q_d^S = {f['q']:.4f}" if adopt else
              f"FALLBACK to decision 33 (b): trap bracket [{q_lo:.4f}, {q_hi:.4f}]"))
        out[key] = dict(d=d, f=f, raw=raw, q_lo=q_lo, q_hi=q_hi, r=r, se_r=se_r, dq=dq,
                        bound=bound, adopt=adopt)
    if {"suzuka", "monza"} <= set(out):
        qs, qm = out["suzuka"]["f"]["q"], out["monza"]["f"]["q"]
        print(f"\nP3 Monza {qm:.4f} < Suzuka {qs:.4f} : {tag(qm < qs, True)}")
    if out:
        figures(out)
    return out


def figures(out):
    import matplotlib.pyplot as plt
    keys = list(out)
    fig, axs = plt.subplots(1, len(keys), figsize=(5.8 * len(keys), 4.4), squeeze=False)
    for ax, key in zip(axs[0], keys):
        o = out[key]
        for j, ((_, s, _), r) in enumerate(zip(o["raw"], o["f"]["res"])):
            x = np.asarray(s) - s[0]
            h = len(x) // 2
            ax.plot(x, r / 1e3, "o-", ms=4, lw=0.8, label=f"run {j}")
            if len(x) >= 4:
                ax.axvline(0.5 * (x[h - 1] + x[h]), color="0.7", lw=0.8, ls=":")
        ax.axhline(0, color="0.5", lw=1)
        ax.set_xlabel("distance along the run [m]")
        ax.set_ylabel("work-energy residual [kJ]")
        ax.set_title(f"{o['d']['circ'].name}: halves q2-q1 {o['dq']:+.4f} "
                     f"(bound {o['bound']:.4f})", fontsize=9)
        ax.legend(fontsize=7)
        ax.grid(alpha=0.3)
    fig.suptitle("Drag fit on the full-deploy window: residuals per run (validation)")
    fig.tight_layout()
    fig.savefig(HERE / "fit_drag_window_validation.png", dpi=130)
    plt.close(fig)

    fig, axs = plt.subplots(2, len(keys), figsize=(5.8 * len(keys), 8.0), squeeze=False)
    for j, key in enumerate(keys):
        o = out[key]
        ax = axs[0][j]
        for k, ((_, s, v), vi) in enumerate(zip(o["raw"], o["f"]["integ"])):
            ax.plot(s, v * 3.6, ".", ms=6, color=f"C{k}")
            ax.plot(s, vi * 3.6, "-", color=f"C{k}", lw=1)
        ax.set_xlabel("lap s [m]")
        ax.set_ylabel("speed [km/h]")
        ax.set_title(f"{o['d']['circ'].name}: measured (dots) vs model at q_hat (lines)",
                     fontsize=9)
        ax.grid(alpha=0.3)
        ax = axs[1][j]
        ax.errorbar([o["f"]["q"]], [0], xerr=[2 * o["f"]["sig"]], fmt="o", color="k",
                    capsize=4, label=f"q_hat +- 2 sigma (r = {o['r']:.2f})")
        ax.axvspan(o["q_lo"], o["q_hi"], color="tab:blue", alpha=0.15,
                   label="trap bracket: P_K 0 -> curve ii")
        ax.set_yticks([])
        ax.set_xlabel("q_d^S [kg/m]")
        ax.set_title(f"trap v* {o['d']['v_t']*3.6:.1f} km/h: "
                     f"{'ADOPT' if o['adopt'] else 'FALLBACK (b)'}", fontsize=9)
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3, axis="x")
    fig.suptitle("Drag fit on the full-deploy window (engineering)")
    fig.tight_layout()
    fig.savefig(HERE / "fit_drag_window_engineering.png", dpi=130)
    plt.close(fig)
    print("\nfigures: scripts/fit_drag_window_{validation,engineering}.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("probe", "fit"))
    ap.add_argument("--circuit", choices=CIRCUITS, nargs="*", default=list(CIRCUITS))
    a = ap.parse_args()
    if a.mode == "probe":
        probe(a.circuit)
    else:
        fit(a.circuit)


if __name__ == "__main__":
    main()