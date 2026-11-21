"""Decision 23a, stage 1: the grip fit on the solver's curvature definition -- built
and checked here, NOT yet switched in (plot_gate1_qss.fit_grip is unchanged).

Why. The corner-speed diagnosis (corner_speed_diag.py) found the committed grip fit
reads curvature at the measured speed minimum (a median 0.66 of the corner's peak),
while the solvers are limited by the peak; and its edge / dip exclusions removed every
corner above 211 km/h. One consistent definition removed the -50 km/h corner bias.

The new samples (aero.build_apex_samples). The solvers interpolate kappa linearly
between the world grid nodes (kappa_on_raw at the raw trace points; collo_world,
qss resample), so the tightest curvature any mesh can see in a corner -- the one
that sets v_c = sqrt(mu m g cos(theta) / (m |kappa| - mu q_l)) -- is max |kappa| over
the grid nodes inside the corner (approached as the mesh is refined). Each corner of
world["corners"] (the same segmentation as before, independent of mu / q_l) gives
(kappa_pk, theta_pk) at that node and v = the measured minimum within +-50 m. A
corner is FLAT when the driver is at full throttle with no brake at that minimum
(independent of mu / q_l: no circularity), UNMEASURED on a sample gap (the
hazard.windows rule); otherwise used. Same OLS (aero.fit_corner_grip).
  Corners braking at the minimum (brake > 50, the old max_brake) are excluded in the
  primary (run 2 on; see RUN RECORD); the brake-included fit is the sensitivity.

Knock-ons computed here, not applied:
  q_d  closed at the step-4 speed trap with rolling resistance on the downforce load:
       q_d = [F_drive - c_rr (m g cos th + q_l v^2) - m g sin th] / v^2, so
       dq_d / dq_l = -c_rr (fit_gate1_drag.solve_qd, reused; trap via pick_trap).
  windows  the non-flat test uses mu, q_l (hazard.windows): the window set may change.

Checks (PASS / FAIL), registered before the run:
  C1 fit_grip reproduces the committed mu 1.6575, q_l 3.3234 (1e-4)
  C2 the three-pass at the committed (mu, q_l, q_d 0.73) reproduces 91.781 s (1 ms)
  C3 solve_qd at the committed q_l reproduces Q_D_PROVISIONAL 0.73 to its rounding (5e-3)
  C4 every used sample's |kappa| equals max |kappa_on_raw| over the grid nodes in its
     corner (independent recomputation)
  C5 >= 8 used corners
A-priori (Rule 13), registered before the run:
  P1 of the 18 corners: 4 unmeasured (the 3998-5752 m hole), 1-4 flat, 10-13 used
  P2 new fit mu in [1.5, 2.0], q_l in [4.0, 6.2] (diagnosis refit on the ds-4 mesh peak:
     1.72 / 4.95; the grid peak is >= the mesh peak)
  P3 leave-one-out: median |v_c(-i) - v_meas,i| <= 20 km/h (out of sample)
  P4 brake-excluded variant: mu and q_l each inside the main fit's 95 % bootstrap CI
  P5 three-pass at the new (mu, q_l, q_d) on the 11 step-6 clean apexes: median
     (model - measured) corner minimum in [-10, +10] km/h, median |.| <= 20 km/h
  P6 three-pass lap at the new values in [87.0, 89.5] s (measured 88.78; the
     straights were already 0.65 s faster than measured)
  P7 re-closed q_d in [0.69, 0.725]
  P8 hazard windows at the new (mu, q_l): 13-15 (committed 15)

Two graphs (Rule 14), into scripts/:
  grip_fit_peak_validation.png   leave-one-out predicted vs measured corner minimum
                                 (committed fit vs new fit), 45-degree line
  grip_fit_peak_engineering.png  three-pass v(s): committed vs new fit vs measured

RUN RECORD (Rule 17)
  Run 0 (21 Nov 2026): crashed -- build_apex_samples skipped a corner with no grid
    node, misaligning samples with bounds; fixed (one sample per corner, "no-node").
  Run 1 (21 Nov 2026), primary = brake-INCLUDED: C1-C5 PASS. 21 corners: 11 used,
    4 flat, 5 unmeasured (P1 MISSED: 5 corners lie in the hole, not 4 -- my count),
    1 no-node. Fit mu 1.095 [-0.35, 2.01], q_l 9.10 [-49, 60]: not identified. Three
    used corners had 100 % brake at the minimum; 2776 m (R 109 m, 140 km/h, dip 0.46)
    is the hairpin's braking zone, not its own grip limit (LOO: infinite speed).
    P2, P3, P5-P8 MISSED; P4 PASS only through the meaningless main CI.
    Brake-excluded variant: mu 1.689, q_l 5.292, R^2 0.947, n 8.
  Design error, recorded: the regression assumes pure lateral load (F_x ~ 0); a
  corner braking at its minimum violates that premise, so brake exclusion belongs in
  the primary (the old fit had it), not in a sensitivity variant.
  Run 2: primary = brake-EXCLUDED (aero reason "brake", brake > 50), variant =
  brake-included. Checks and P1-P8 bands unchanged; P1 judged as registered; P4 now
  asks whether the brake-included fit lies inside the primary's CI (run 1 says no).
  Run 2 (21 Nov 2026), the record: C1-C5 PASS (8 used corners, the C5 floor). Fit
    mu 1.689 [0.99, 2.40], q_l 5.292 [2.92, 11.31], R^2 0.947. q_d 0.73 -> 0.7095.
    P1 MISSED (count, as run 1). P2 PASS. P3 PASS: LOO median 10.1 km/h (committed
    43.2). P4 "PASS" but uninformative: the primary CI is wide enough to hold run 1's
    mu 1.09 / q_l 9.10. P5 PASS: three-pass corner minima median -1.8, |.| 6.9 km/h
    (committed -50). P6 MISSED: three-pass lap 80.882 s, 7.9 s FASTER than measured
    (committed 3.0 s slower). P7 PASS. P8 PASS (13 windows).
  Verdict: the corner minima match, but for the wrong reason. mu q_l / m = 0.01161 1/m,
  so every corner with R > 86 m is flat-capable at any speed, and corners near R 70 m
  are hypersensitive: 2271 m (R 71) runs ~300 km/h vs 237 measured, at ~9.5 g lateral.
  The same q_l as normal load gives ~9.9 g braking at 300 km/h (committed ~6.7 g).
  Published F1 figures: lateral up to ~6-6.5 g, peak braking ~5.5-6 g. The fitted
  q_l is not a downforce: it absorbs the curvature over-read (corner_speed_diag: 7.5 g
  implied at T1 on the peak kappa). NOT SWITCHED IN (decision 23a closes, stop rule):
  build_apex_samples is kept -- it is the consistent definition -- and waits for a
  better geometry.

Run:  .venv\\Scripts\\python scripts\\grip_fit_peak.py > data\\grip_fit_peak.txt
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.hazard.windows import GAP_FACTOR, corner_speed
from stresstest.physics import aero
from stresstest.physics.grip import G_STD

HERE = Path(__file__).resolve().parent
MS_TO_KMH = 3.6
APEX_HALF_M = aero.APEX_HALF_M

REF_MU, REF_QL, REF_QD, REF_LAP = 1.6575, 3.3234, 0.73, 91.781
TOL_FIT, TOL_LAP, TOL_QD = 1e-4, 1e-3, 5e-3
N_USED_MIN = 8

P1_UNMEAS, P1_FLAT, P1_USED = 4, (1, 4), (10, 13)
P2_MU, P2_QL = (1.5, 2.0), (4.0, 6.2)
P3_LOO_KMH = 20.0
P5_MED, P5_ABS = (-10.0, 10.0), 20.0
P6_LAP = (87.0, 89.5)
P7_QD = (0.69, 0.725)
P8_NWIN = (13, 15)


# ----------------------------------------------------------------------------- inputs
def load_inputs():
    from fit_gate1_drag import pick_trap, solve_qd
    from hazard_windows_suzuka import build_windows
    from plot_gate1_qss import (COUNTRY, DS_MESH, Q_D_PROVISIONAL, R_CORNER,
                                RULE_VERSION, SESSION, YEAR, _scaled_bounds,
                                build_gears, fit_grip, held_value_mask, make_closures,
                                resample)
    from stresstest.hazard.windows import hazard_windows
    from stresstest.physics import qss
    from stresstest.rulebook.loader import load_rulebook
    from stresstest.world.align import align_car_data
    from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy

    b = build_windows()
    world, m = b["world"], b["m"]
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    car = load_car_data(YEAR, COUNTRY, SESSION)
    rb = load_rulebook(RULE_VERSION)
    aligned = align_car_data(trace, car)
    bad = held_value_mask(aligned.speed)
    grip = fit_grip(world, aligned, m)
    sched, _ = build_gears(car, trace)
    drive_force_at, deploy_dc_at = make_closures(rb, sched)
    s_u, kappa_u, theta_u, v_meas_u, span = resample(world, aligned, bad, DS_MESH)
    L = world["lap_length"]

    sa, va = aligned.s[~bad], aligned.speed[~bad]
    ss = np.sort(np.mod(sa, L))
    gap_tol = GAP_FACTOR * float(np.median(np.diff(np.r_[ss, ss[0] + L])))
    bounds = [_scaled_bounds(sg, world["scale"]) for sg in world["corners"]]
    samples = aero.build_apex_samples(
        bounds, world["s_raw"], world["kappa_on_raw"], world["theta_raw"], sa, va,
        aligned.throttle[~bad], aligned.brake[~bad], L, gap_tol)

    i_t, s_star, v_star = pick_trap(aligned, bad)
    th_star = float(np.interp(s_star, world["s_raw"], world["theta_raw"]))
    f_star = float(drive_force_at(v_star, i_t))

    def three_pass(mu, q_l, q_d):
        r = qss.solve_qss(s_u, kappa_u, theta_u, m, mu, q_l, q_d, drive_force_at,
                          deploy_dc_at, lap_length=L)
        return r.s, r.v, r.lap_time_s

    def qd(q_l):
        return float(solve_qd(f_star, m, v_star, th_star, q_l))

    def windows(mu, q_l):
        w, _, _ = hazard_windows(b["segs"], b["s_c"], L, m=m, mu=mu, q_l=q_l,
                                 s_meas=b["s_meas"], v_meas=b["v_meas"], g=G_STD,
                                 r_detect=R_CORNER, scale=world["scale"])
        return [(x.apex_in, x.apex_out) for x in w]
    return dict(m=m, L=float(L), grip=grip, samples=samples, bounds=bounds,
                s_raw=world["s_raw"], kappa_on_raw=world["kappa_on_raw"],
                s_meas=b["s_meas"], v_meas=b["v_meas"], gap_tol=gap_tol,
                apexes=sorted({float(w.apex_in) for w in b["wins"]}),
                q_d0=float(Q_D_PROVISIONAL), three_pass=three_pass, qd=qd,
                windows=windows)


# --------------------------------------------------------------------------- analysis
def _cyc(a, b, L):
    return (np.asarray(a, float) - b + L / 2.0) % L - L / 2.0


def _clean_min(sm, vm, a, L, gap_tol):
    """Measured minimum within +-APEX_HALF_M of a, or NaN on a sample gap."""
    d = _cyc(sm, a, L)
    nb = np.abs(d) <= APEX_HALF_M
    if nb.sum() < 3:
        return np.nan
    gaps = np.diff(np.r_[-APEX_HALF_M, np.sort(d[nb]), APEX_HALF_M])
    return float(np.min(vm[nb])) if gaps.max() <= gap_tol else np.nan


def analyse(inp):
    m, L, g0 = inp["m"], inp["L"], inp["grip"]
    out = dict(checks={}, notes=[])
    ck = out["checks"]
    smp = inp["samples"]
    used = [c for c in smp if not c.flat]
    out["counts"] = {r: sum(c.reason == r for c in smp)
                     for r in ("ok", "flat", "brake", "unmeasured", "no-node")}

    ck["C1"] = abs(g0.mu - REF_MU) <= TOL_FIT and abs(g0.q_l - REF_QL) <= TOL_FIT
    s_raw, k_raw = np.asarray(inp["s_raw"], float), np.asarray(inp["kappa_on_raw"], float)
    c4 = True
    for c, (s0, s1) in zip(smp, inp["bounds"]):
        if c.flat:
            continue
        on = aero._in_range(s_raw, s0, s1, L)
        c4 &= bool(np.isclose(abs(c.kappa), np.max(np.abs(k_raw[on])), rtol=0, atol=0))
    ck["C4"] = c4 and len(smp) == len(inp["bounds"])
    ck["C5"] = len(used) >= N_USED_MIN

    fit = aero.fit_corner_grip(smp, m) if len(used) >= 3 else None
    # sensitivity: the brake-excluded corners put back (run 1's primary)
    var_smp = [aero.CornerSample(s=c.s, v=c.v, kappa=c.kappa, theta=c.theta,
                                 brake=c.brake, flat=False, reason="brake-included")
               if c.reason == "brake" else c for c in smp]
    try:
        fvar = aero.fit_corner_grip(var_smp, m)
    except ValueError as e:
        fvar = None
        out["notes"].append(f"brake-included variant: {e}")
    out.update(fit=fit, fvar=fvar)

    # leave-one-out, committed fit and new fit, on the used corners
    loo = []
    for i, c in enumerate(used):
        rest = [x for j, x in enumerate(used) if j != i]
        try:
            fi = aero.fit_corner_grip(rest, m, n_boot=20) if len(rest) >= 3 else None
        except ValueError:
            fi = None
        v_new = (float(corner_speed(abs(c.kappa), m, fi.mu, fi.q_l, G_STD))
                 if fi is not None else np.nan)
        v_old = float(corner_speed(abs(c.kappa), m, g0.mu, g0.q_l, G_STD))
        loo.append(dict(s=c.s, v=c.v, v_loo=v_new, v_old=v_old))
    out["loo"] = loo

    # knock-ons: q_d, three-pass, windows
    q_d_ref = inp["qd"](g0.q_l)
    ck["C3"] = abs(q_d_ref - inp["q_d0"]) <= TOL_QD
    s0_, v0_, lap0 = inp["three_pass"](g0.mu, g0.q_l, inp["q_d0"])
    ck["C2"] = abs(lap0 - REF_LAP) <= TOL_LAP
    out.update(q_d_ref=q_d_ref, lap0=lap0, s_tp=s0_, v_tp0=v0_)
    if fit is not None:
        q_d_new = inp["qd"](fit.q_l)
        s1_, v1_, lap1 = inp["three_pass"](fit.mu, fit.q_l, q_d_new)
        out.update(q_d_new=q_d_new, lap1=lap1, v_tp1=v1_)
        out["n_win"] = len(inp["windows"](fit.mu, fit.q_l))
    out["n_win0"] = len(inp["windows"](g0.mu, g0.q_l))

    # corner minima at the step-6 apexes
    rows = []
    sm, vm = np.asarray(inp["s_meas"], float), np.asarray(inp["v_meas"], float)
    for a in inp["apexes"]:
        vmeas = _clean_min(sm, vm, a, L, inp["gap_tol"])
        nb = np.abs(_cyc(out["s_tp"], a, L)) <= APEX_HALF_M
        r = dict(apex=a, v_meas=vmeas, v_old=float(np.min(out["v_tp0"][nb])))
        if "v_tp1" in out:
            r["v_new"] = float(np.min(out["v_tp1"][nb]))
        rows.append(r)
    out["minima"] = rows
    return out


# ----------------------------------------------------------------------------- report
def _pf(x):
    return "PASS" if x else "FAIL"


def _pm(x):
    return "PASS" if x else "PREDICTION MISSED"


def _inb(x, b):
    return bool(np.isfinite(x) and b[0] <= x <= b[1])


def report(inp, out):
    K = MS_TO_KMH
    ck = out["checks"]
    g0, fit, fvar = inp["grip"], out["fit"], out["fvar"]
    print("=== decision 23a stage 1: grip fit on the solver's peak curvature "
          "(R26 Suzuka Q; NOT switched in) ===")
    print(f"committed fit mu {g0.mu:.4f} q_l {g0.q_l:.4f}; three-pass {out['lap0']:.3f} s; "
          f"q_d re-closed at committed q_l {out['q_d_ref']:.4f} (constant {inp['q_d0']})")
    for c in ("C1", "C2", "C3", "C4", "C5"):
        print(f"{c} {_pf(ck.get(c, False))}")
    for nt in out["notes"]:
        print(f"!! {nt}")
    gate = all(ck.get(c, False) for c in ("C1", "C2", "C3", "C4", "C5"))
    if not gate:
        print("!! a correctness check FAILED -> verdicts blocked; data below is PARTIAL")

    print("--- apex samples (aero.build_apex_samples) ---")
    for c in inp["samples"]:
        v = c.v * K if np.isfinite(c.v) else np.nan
        r_m = 1 / abs(c.kappa) if c.kappa != 0 else np.inf
        print(f"   s {c.s:7.0f} m  |kappa_pk| {abs(c.kappa):.5f} (R {r_m:5.0f} m)"
              f"  v_min {v:6.1f} km/h  brake {c.brake:5.1f}  dip {c.dip:.2f}  {c.reason}")
    print(f"   counts: {out['counts']}")
    if fit is not None:
        print(f"--- new fit: mu {fit.mu:.4f} [{fit.mu_lo:.3f}, {fit.mu_hi:.3f}]  q_l "
              f"{fit.q_l:.4f} [{fit.q_l_lo:.3f}, {fit.q_l_hi:.3f}]  R^2 {fit.r2:.3f}  n {fit.n}")
    if fvar is not None:
        print(f"--- brake-included variant: mu {fvar.mu:.4f}  q_l {fvar.q_l:.4f}  "
              f"R^2 {fvar.r2:.3f}  n {fvar.n}")
    print("--- leave-one-out corner minima (km/h): measured / LOO new fit / committed ---")
    for r in out["loo"]:
        print(f"   s {r['s']:7.0f}  {r['v'] * K:6.1f}  {r['v_loo'] * K:6.1f}  "
              f"{r['v_old'] * K:6.1f}")
    if "lap1" in out:
        print(f"--- knock-ons: q_d {inp['q_d0']} -> {out['q_d_new']:.4f};  three-pass "
              f"{out['lap0']:.3f} -> {out['lap1']:.3f} s (measured 88.78);  windows "
              f"{out['n_win0']} -> {out['n_win']}")
    print("--- three-pass corner minima at the step-6 apexes (km/h) ---")
    for r in out["minima"]:
        print(f"   apex {r['apex']:7.0f}  meas {r['v_meas'] * K:6.1f}  committed "
              f"{r['v_old'] * K:6.1f}  new {r.get('v_new', np.nan) * K:6.1f}")

    if not gate or fit is None:
        print("predictions not judged (correctness gate failed)")
        return
    n = out["counts"]
    p1 = (n["unmeasured"] == P1_UNMEAS and P1_FLAT[0] <= n["flat"] <= P1_FLAT[1]
          and P1_USED[0] <= n["ok"] <= P1_USED[1])     # judged as registered (run 1)
    print(f"P1 unmeasured {n['unmeasured']} (= {P1_UNMEAS}), flat {n['flat']} {P1_FLAT}, "
          f"used {n['ok']} {P1_USED}: {_pm(p1)}  [no-node {n['no-node']}: a class added "
          f"after run 1 crashed on it, not predicted; brake {n['brake']}: excluded "
          f"from run 2's primary]")
    print(f"P2 mu {fit.mu:.3f} in {P2_MU}, q_l {fit.q_l:.3f} in {P2_QL}: "
          f"{_pm(_inb(fit.mu, P2_MU) and _inb(fit.q_l, P2_QL))}")
    lo = np.array([abs(r["v_loo"] - r["v"]) * K for r in out["loo"]])
    lo_old = np.array([abs(r["v_old"] - r["v"]) * K for r in out["loo"]])
    mlo = float(np.nanmedian(lo))
    print(f"P3 leave-one-out median |error| {mlo:.1f} km/h (<= {P3_LOO_KMH:g}; committed "
          f"fit on the same corners {np.nanmedian(lo_old):.1f}): {_pm(mlo <= P3_LOO_KMH)}")
    if fvar is not None:
        p4 = fit.mu_lo <= fvar.mu <= fit.mu_hi and fit.q_l_lo <= fvar.q_l <= fit.q_l_hi
        print(f"P4 brake-included mu {fvar.mu:.3f}, q_l {fvar.q_l:.3f} inside the main CI: "
              f"{_pm(p4)}")
    else:
        print("P4 brake-included variant could not be fitted: PREDICTION MISSED")
    d = np.array([(r["v_new"] - r["v_meas"]) * K for r in out["minima"]
                  if np.isfinite(r["v_meas"])])
    md, ma = float(np.median(d)), float(np.median(np.abs(d)))
    print(f"P5 three-pass corner minima (new - measured) median {md:+.1f} km/h in {P5_MED}, "
          f"median |.| {ma:.1f} (<= {P5_ABS:g}) over {d.size} apexes: "
          f"{_pm(_inb(md, P5_MED) and ma <= P5_ABS)}")
    print(f"P6 three-pass lap {out['lap1']:.3f} s in {P6_LAP}: {_pm(_inb(out['lap1'], P6_LAP))}")
    print(f"P7 q_d {out['q_d_new']:.4f} in {P7_QD}: {_pm(_inb(out['q_d_new'], P7_QD))}")
    print(f"P8 windows {out['n_win']} in {P8_NWIN}: "
          f"{_pm(P8_NWIN[0] <= out['n_win'] <= P8_NWIN[1])}")


# ---------------------------------------------------------------------------- figures
def make_figures(inp, out, partial):
    K = MS_TO_KMH
    lab = " [PARTIAL]" if partial else ""
    figA, ax = plt.subplots(figsize=(7.5, 7))
    v = np.array([r["v"] for r in out["loo"]]) * K
    ax.plot(v, np.array([r["v_old"] for r in out["loo"]]) * K, "o", color="tab:red",
            label="committed fit (in its own sample or not)")
    ax.plot(v, np.array([r["v_loo"] for r in out["loo"]]) * K, "s", color="tab:blue",
            label="new fit, leave-one-out")
    lo, hi = 50.0, max(320.0, float(np.nanmax(v)) + 20.0)
    ax.plot([lo, hi], [lo, hi], color="0.4", lw=0.8, label="model = measured")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("measured corner minimum [km/h]")
    ax.set_ylabel("point-mass corner speed at the peak curvature [km/h]")
    ax.set_title(f"Grip fit on the solver's curvature: out-of-sample check{lab}")
    ax.legend(loc="upper left", fontsize=8)
    ax.grid(True, alpha=0.3)
    figA.tight_layout()
    outA = HERE / "grip_fit_peak_validation.png"
    figA.savefig(outA, dpi=130)

    figB, axv = plt.subplots(figsize=(13, 5.5))
    sm, vm = np.asarray(inp["s_meas"], float), np.asarray(inp["v_meas"], float)
    o = np.argsort(np.mod(sm, inp["L"]))
    axv.plot(np.mod(sm, inp["L"])[o] / 1e3, vm[o] * K, ".", color="0.3", ms=2.5,
             label="measured samples")
    axv.plot(out["s_tp"] / 1e3, out["v_tp0"] * K, color="tab:red", lw=1.0,
             label=f"three-pass, committed fit ({out['lap0']:.2f} s)")
    if "v_tp1" in out:
        axv.plot(out["s_tp"] / 1e3, out["v_tp1"] * K, color="tab:blue", lw=1.2,
                 label=f"three-pass, new fit ({out['lap1']:.2f} s)")
    for a in inp["apexes"]:
        axv.axvline(a / 1e3, color="0.8", lw=0.6, ls=":")
    axv.set_xlabel("arc length s [km]")
    axv.set_ylabel("speed [km/h]")
    axv.set_title(f"Three-pass lap: committed vs new grip fit vs measured "
                  f"(R26 Suzuka Q){lab}")
    axv.legend(loc="lower right", fontsize=8)
    axv.grid(True, alpha=0.3)
    figB.tight_layout()
    outB = HERE / "grip_fit_peak_engineering.png"
    figB.savefig(outB, dpi=130)
    plt.close("all")
    print(f"figures: {outA.name}, {outB.name} in scripts/")


def main():
    inp = load_inputs()
    out = analyse(inp)
    report(inp, out)
    make_figures(inp, out, partial=not all(out["checks"].values()))


if __name__ == "__main__":
    main()