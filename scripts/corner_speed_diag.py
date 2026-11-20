"""Corner-speed diagnosis (decision 22a): why the model's corners are ~52 km/h slow.

Why. Gate 1 step 6 (gate1_step6.py) found every clean non-flat corner of the R26 Suzuka
Q lap slower in the model than measured (median -52 km/h; hairpin -2, T1 -76, Esses
-48..-75), far beyond a point-mass apex bias. The model's corner speed is the grip-
limited point-mass speed
    v_c = sqrt( mu g m cos(theta) / (m |kappa| - mu q_l) )        (grip.apex_speed)
so a slow v_c needs |kappa| read too high, or mu / q_l fitted too low. This script
measures which, from the world + fit + measured lap only. No solve, nothing changed.
STOP RULE (decision 22a): one diagnosis, then at most one world/grip fix, chosen with
its re-solve cost on the table.

Three candidate causes and what separates them (derivation, Rule 10):
  GEOMETRY  the smoothed-spline curvature over-reads quick corners (4 Hz GPS, ~16 m
            sample spacing; track_geometry with s = SMOOTH_PER_POINT * n). Then the
            peak |kappa| near an apex depends strongly on the smoothing, and no single
            (mu, q_l) reconciles all corners.
  LOCATION  fit_corner_grip regresses y = m v^2 |kappa| = mu (m g cos theta) + mu q_l v^2
            with kappa read AT the measured speed minimum (aero.build_corner_samples),
            while the solver is limited by the PEAK |kappa| of the corner. If the
            minimum sits off the curvature peak, the fit's kappa is low -> mu low.
  SET       the fit uses only corners passing its edge / dip / brake tests. If those
            are mostly slow corners, mu is pinned by low-speed grip and q_l (the
            downforce term, which dominates at speed) is barely identified -> fast
            corners slow, slow corners right (the hairpin matches).
Implied coefficients per corner, from the measured minimum speed v_m:
    mu_i  = m v_m^2 |kappa| / (m g cos theta + q_l v_m^2)           (q_l fixed at the fit)
    q_l,i = (m v_m^2 |kappa| / mu - m g cos theta) / v_m^2          (mu fixed at the fit)
Refits (aero.fit_corner_grip, the same OLS, reused): over ALL clean non-flat corners,
once with kappa at the measured minimum (the fit's definition, new corner set) and once
with the solver's peak kappa (the solver's definition). If the solver-definition refit
reproduces the measured minima, the point mass + geometry are adequate and the fit's
corner set / definition is the fault.

Definitions (Rule 24 knobs disclosed):
  apexes      the non-flat apexes of the committed Group-3 windows (window ends)
  clean       >= MIN_SAMPLES measured samples within +-APEX_HALF_M and no sample gap
              there longer than the hazard.windows gap rule
  kappa_peak  max |kappa| within +-APEX_HALF_M on the ds-4 collocation mesh, from
              world["kappa_on_raw"] exactly as collo_world builds it (what the solver
              sees); kappa_fine: the same on the spline's own fine grid
  smoothing   track_geometry rebuilt at SMOOTH_PER_POINT x SMOOTH_FACTORS

Correctness (PASS / FAIL), registered before the run:
  K1 the x1 rebuild reproduces world["kappa_on_raw"] (max |diff| <= 1e-12 1/m)
  K2 fit_corner_grip on the fit's own samples reproduces the fitted mu, q_l (1e-9 rel)
  K3 at least 8 clean apexes (step 6 counted 11)

A-priori (Rule 13), registered before the run -- my leading hypothesis is SET (q_l
poorly identified), GEOMETRY second:
  Q1 SET: the fit uses <= 6 corners, and >= half of the clean apexes with a measured
     minimum above 200 km/h have no fit sample (excluded or not detected)
  Q2 hairpin kappa_peak changes <= 10 % between smoothing x1 and x4
  Q3 GEOMETRY not dominant: median kappa_peak drop x1 -> x4 over clean apexes < 20 %
  Q4 LOCATION minor: median |s(v_min) - s(kappa_peak)| <= 25 m and median
     kappa(v_min) / kappa_peak >= 0.8
  Q5 the solver-definition refit over all clean apexes leaves median |v_c - v_m| <= 10
     km/h, with q_l' >= 1.5 x the fitted q_l
Verdict rule (registered): SET if Q1 and Q5 pass; GEOMETRY if Q3 or Q5 misses;
LOCATION if Q4 misses. More than one can hold; each is reported.

Two graphs (Rule 14), into scripts/:
  corner_speed_diag_validation.png   kappa(s) at each smoothing on the clean arc, with
                                     the kappa each measured corner minimum REQUIRES at
                                     the fitted (mu, q_l) marked at its apex
  corner_speed_diag_engineering.png  per corner: measured minimum vs v_c at the fit and
                                     at both refits; implied q_l per corner

RESULTS (20 Nov 2026; recorded, Rule 17). K1-K3 PASS. Committed fit mu 1.6575,
  q_l 3.3234 from 6 corners (74-211 km/h); 12 of 18 samples excluded (edge / dip /
  brake), every corner above 211 km/h among them.
  Q1 PASS (6 corners; 5/6 fast clean apexes without a fit sample).
  Q2 MISSED: hairpin kappa_peak moves 21.7 % x1 -> x4, NOT monotone in the smoothing
     (x0.5 / 1 / 2 / 4: 0.0537 / 0.0475 / 0.0639 / 0.0579) -- the spline curvature
     peak is noisy, not smoothly over-read.
  Q3 PASS (median drop -3.4 %). Design limit, recorded: Q3 tests a SYSTEMATIC drop
     and cannot see non-monotone scatter (2275 m: 0.0245 / 0.0137 / 0.0110 / 0.0108).
  Q4 MISSED: median |s(v_min) - s(kappa_peak)| 34.7 m, kappa(v_min)/kappa_peak 0.66
     (0.16-0.27 at the edge-excluded corners: their minimum is in the braking zone).
  Q5 MISSED: peak-kappa refit over all 11 clean apexes mu 1.723 [1.456, 2.361],
     q_l 4.952 [2.909, 6.304], R^2 0.942; median v_c - v_meas -3.1 km/h (committed
     fit -50.1), median |.| 16.4 (max 51.8 at 2275 m); q_l' 1.49 x (needed 1.5).
     Fit-definition refit (kappa at v_min, all corners): R^2 0.044, q_l -0.46 --
     unusable.
  VERDICT (registered rule): GEOMETRY + LOCATION. Reading: the -50 km/h bias is the
  fit/solver definition mismatch (fit reads kappa at the measured minimum, solver is
  limited by the peak) plus the corner set it forced (the edge/dip exclusions remove
  exactly the corners where the two differ); one consistent definition removes it
  (median -3.1). The +-16 km/h left is curvature noise from the 4 Hz trace. Implied
  lateral acceleration at the peak kappa reaches 7.5 g (T1), 6.5 g (1171 m): an
  over-read signal, to be checked against a cited value before it is used.

Run:  .venv\\Scripts\\python scripts\\corner_speed_diag.py > data\\corner_speed_diag.txt
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.hazard.windows import GAP_FACTOR, corner_speed
from stresstest.physics import aero
from stresstest.physics.aero import CornerSample
from stresstest.physics.grip import G_STD

HERE = Path(__file__).resolve().parent
MS_TO_KMH = 3.6
DS = 4.0                              # the solver mesh the step-6 laps live on
APEX_HALF_M = 50.0                    # as gate1_step6 (corner minima)
MIN_SAMPLES = 3
SMOOTH_FACTORS = (0.5, 1.0, 2.0, 4.0)
FAST_KMH = 200.0                      # Q1: "fast corner" by measured minimum
HAIRPIN_MAX_KMH = 100.0               # the slowest clean corner below this = hairpin
TOL_K1 = 1e-12
TOL_K2 = 1e-9
N_CLEAN_MIN = 8

Q1_MAX_USED = 6
Q2_HAIRPIN_REL = 0.10
Q3_MEDIAN_DROP = 0.20
Q4_DS_M = 25.0
Q4_RATIO = 0.8
Q5_RESID_KMH = 10.0
Q5_QL_FACTOR = 1.5


# ----------------------------------------------------------------------------- inputs
def kappa_variants(x, y, s_raw, factors, smooth_per_point):
    """kappa on the raw-sample axis for each smoothing factor, built exactly as
    plot_gate1_qss.build_world does (track_geometry + scale + interp). Returns
    {factor: (kappa_on_raw, s_fine_on_raw_axis, kappa_fine)}."""
    from stresstest.world.geometry import track_geometry
    n = len(x)
    out = {}
    for f in factors:
        geo = track_geometry(x, y, smooth=f * smooth_per_point * n, n_eval=max(2000, n))
        scale = s_raw[-1] / geo.s[-1]
        out[f] = (np.interp(s_raw, geo.s * scale, geo.kappa), geo.s * scale, geo.kappa)
    return out


def load_inputs():
    from collocate_gate1 import collo_world
    from hazard_windows_suzuka import build_windows
    from plot_gate1_qss import COUNTRY, SESSION, SMOOTH_PER_POINT, YEAR, _scaled_bounds
    from stresstest.world.align import align_car_data
    from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy

    b = build_windows()
    world, m, grip = b["world"], b["m"], b["grip"]
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    car = load_car_data(YEAR, COUNTRY, SESSION)
    aligned = align_car_data(trace, car)    # the fit's own inputs (as fit_grip)
    bounds = [_scaled_bounds(sg, world["scale"]) for sg in world["corners"]]
    samples = aero.build_corner_samples(bounds, world["s_raw"], world["kappa_on_raw"],
                                        world["theta_raw"], aligned.s, aligned.speed,
                                        aligned.brake, world["lap_length"])
    s4, _, _, L = collo_world(world, DS)
    kv = kappa_variants(np.asarray(trace.x, float), np.asarray(trace.y, float),
                        world["s_raw"], SMOOTH_FACTORS, SMOOTH_PER_POINT)
    return dict(m=m, mu=grip.mu, q_l=grip.q_l, L=float(L), s4=s4,
                s_raw=world["s_raw"], kappa_on_raw=world["kappa_on_raw"],
                theta_raw=world["theta_raw"], kv=kv, samples=samples,
                s_meas=b["s_meas"], v_meas=b["v_meas"],
                apexes=sorted({float(w.apex_in) for w in b["wins"]}))


# --------------------------------------------------------------------------- analysis
def _cyc(a, b, L):
    """Signed cyclic distance a - b in (-L/2, L/2]."""
    return (np.asarray(a, float) - b + L / 2.0) % L - L / 2.0


def _gap_ok(s_samples, lo_hi, L):
    """No sample gap longer than the hazard.windows rule inside [lo, hi] (cyclic)."""
    ss = np.sort(np.mod(np.asarray(s_samples, float), L))
    gaps = np.diff(np.r_[ss, ss[0] + L])
    tol = GAP_FACTOR * float(np.median(gaps))
    a, b = lo_hi
    span = (b - a) % L
    d = np.sort((ss - a) % L)
    d = d[d <= span]
    if d.size == 0:
        return False
    return bool(np.max(np.diff(np.r_[0.0, d, span])) <= tol)


def implied_mu(m, v, kappa, theta, q_l, g=G_STD):
    return m * v ** 2 * np.abs(kappa) / (m * g * np.cos(theta) + q_l * v ** 2)


def implied_ql(m, v, kappa, theta, mu, g=G_STD):
    return (m * v ** 2 * np.abs(kappa) / mu - m * g * np.cos(theta)) / v ** 2


def analyse(inp):
    """Every number of the report (pure: no I/O, no print)."""
    m, mu, ql, L = inp["m"], inp["mu"], inp["q_l"], inp["L"]
    s_raw = np.asarray(inp["s_raw"], float)
    s4 = np.asarray(inp["s4"], float)
    k_raw = np.asarray(inp["kappa_on_raw"], float)
    k4 = np.interp(s4, s_raw, k_raw, period=L)               # as collo_world
    th_raw = np.asarray(inp["theta_raw"], float)
    sm, vm = np.asarray(inp["s_meas"], float), np.asarray(inp["v_meas"], float)
    out = dict(checks={}, rows=[], notes=[])
    ck = out["checks"]

    kv = inp["kv"]
    ck["K1"] = (1.0 in kv and
                float(np.max(np.abs(kv[1.0][0] - k_raw))) <= TOL_K1)
    try:
        fit0 = aero.fit_corner_grip(inp["samples"], m)
        ck["K2"] = (abs(fit0.mu - mu) <= TOL_K2 * mu and
                    abs(fit0.q_l - ql) <= TOL_K2 * abs(ql))
    except ValueError as e:
        ck["K2"] = False
        out["notes"].append(f"K2 refit failed: {e}")
    used = [c for c in inp["samples"] if not c.flat]
    out["fit_samples"] = inp["samples"]

    for a in inp["apexes"]:
        nb4 = np.abs(_cyc(s4, a, L)) <= APEX_HALF_M
        nbm = np.abs(_cyc(sm, a, L)) <= APEX_HALF_M
        clean = int(nbm.sum()) >= MIN_SAMPLES and _gap_ok(
            sm, (a - APEX_HALF_M, a + APEX_HALF_M), L)
        i4 = np.flatnonzero(nb4)
        j = i4[np.argmax(np.abs(k4[i4]))]
        kpk, s_kpk = float(abs(k4[j])), float(s4[j])
        th = float(np.interp(a, s_raw, th_raw, period=L))
        row = dict(apex=a, clean=clean, kpk=kpk, s_kpk=s_kpk, theta=th)
        # fine-grid peak and smoothing sensitivity
        for f, (_, sf, kf) in kv.items():
            nbf = np.abs(_cyc(sf, a, L)) <= APEX_HALF_M
            row[f"kfine_{f:g}"] = float(np.max(np.abs(kf[nbf]))) if nbf.any() else np.nan
            kr4 = np.interp(s4, s_raw, kv[f][0], period=L)
            row[f"kpk_{f:g}"] = float(np.max(np.abs(kr4[i4])))
        row["vc_fit"] = float(corner_speed(kpk, m, mu, ql, G_STD))
        if clean:
            jm = np.flatnonzero(nbm)[np.argmin(vm[nbm])]
            v_m, s_m = float(vm[jm]), float(sm[jm])
            k_at = float(abs(np.interp(s_m, s_raw, k_raw, period=L)))
            row.update(v_m=v_m, s_m=s_m, k_at=k_at, ds=float(_cyc(s_m, s_kpk, L)),
                       ratio=k_at / kpk, mu_i=float(implied_mu(m, v_m, kpk, th, ql)),
                       ql_i=float(implied_ql(m, v_m, kpk, th, mu)),
                       ay_g=v_m ** 2 * kpk / G_STD,
                       k_req=float(mu * (m * G_STD * np.cos(th) + ql * v_m ** 2)
                                   / (m * v_m ** 2)))
        near = [c for c in inp["samples"] if abs(_cyc(c.s, a, L)) <= 2 * APEX_HALF_M]
        row["fit"] = ("used" if any(not c.flat for c in near) else
                      ("excl:" + "/".join(c.reason for c in near) if near else "no sample"))
        out["rows"].append(row)

    cl = [r for r in out["rows"] if r["clean"]]
    ck["K3"] = len(cl) >= N_CLEAN_MIN
    out["n_used"] = len(used)

    # refits over all clean apexes (aero.fit_corner_grip, reused)
    def refit(kkey):
        smp = [CornerSample(s=r["s_m"], v=r["v_m"], kappa=r[kkey], theta=r["theta"],
                            brake=0.0, flat=False) for r in cl]
        try:
            return aero.fit_corner_grip(smp, m)
        except ValueError:
            return None
    out["refit_def"] = refit("k_at")         # fit's definition, all clean corners
    out["refit_pk"] = refit("kpk")           # solver's definition
    for r in cl:
        for nm in ("refit_def", "refit_pk"):
            f = out[nm]
            kk = r["k_at"] if nm == "refit_def" else r["kpk"]
            r[f"vc_{nm}"] = (float(corner_speed(kk, m, f.mu, f.q_l, G_STD))
                             if f is not None else np.nan)
    out["clean_rows"] = cl
    return out


# ----------------------------------------------------------------------------- report
def _pf(x):
    return "PASS" if x else "FAIL"


def _pm(x):
    return "PASS" if x else "PREDICTION MISSED"


def _med(x):
    x = np.asarray([v for v in x if np.isfinite(v)], float)
    return float(np.median(x)) if x.size else np.nan


def _med_inf(x):
    """Median keeping +inf (a corner the fit calls flat counts as a large miss)."""
    x = np.asarray([v for v in x if not np.isnan(v)], float)
    return float(np.median(x)) if x.size else np.nan


def report(inp, out):
    ck = out["checks"]
    K = MS_TO_KMH
    print(f"=== corner-speed diagnosis (R26 Suzuka Q): fit mu {inp['mu']:.4f}, "
          f"q_l {inp['q_l']:.4f} kg/m, m {inp['m']:.0f} kg, {out['n_used']} fit corners ===")
    for c in ("K1", "K2", "K3"):
        print(f"{c} {_pf(ck.get(c, False))}")
    for nt in out["notes"]:
        print(f"!! {nt}")
    gate = all(ck.get(c, False) for c in ("K1", "K2", "K3"))
    if not gate:
        print("!! a correctness check FAILED -> verdicts blocked; data below is PARTIAL")

    print("--- fit samples (aero.build_corner_samples: kappa at the measured minimum) ---")
    for c in out["fit_samples"]:
        print(f"   s {c.s:7.0f} m  v {c.v * K:6.1f} km/h  |kappa| {abs(c.kappa):.5f}  "
              f"R {1 / max(abs(c.kappa), 1e-9):6.0f} m  dip {c.dip:.2f}  "
              f"{'USED' if not c.flat else 'excluded: ' + c.reason}")

    print("--- per apex (kappa 1/m; R = 1/kappa_peak; speeds km/h) ---")
    print("    apex  clean  v_meas  vc_fit  R_pk  kpk_x0.5  x1      x2      x4    "
          "k@vmin  ratio  ds[m]  mu_i   ql_i   ay[g]  k_req   fit")
    for r in out["rows"]:
        v = r.get("v_m", np.nan) * K
        print(f"   {r['apex']:6.0f}  {'yes' if r['clean'] else 'no ':5s} {v:6.1f}  "
              f"{r['vc_fit'] * K:6.1f} {1 / r['kpk']:5.0f}  "
              + "  ".join(f"{r[f'kpk_{f:g}']:.5f}" for f in SMOOTH_FACTORS)
              + f"  {r.get('k_at', np.nan):.5f} {r.get('ratio', np.nan):5.2f} "
              f"{r.get('ds', np.nan):6.0f} {r.get('mu_i', np.nan):5.2f} "
              f"{r.get('ql_i', np.nan):6.2f} {r.get('ay_g', np.nan):5.2f}  "
              f"{r.get('k_req', np.nan):.5f}  {r['fit']}")

    cl = out["clean_rows"]
    for nm, lab in (("refit_def", "kappa at v_min (fit definition)"),
                    ("refit_pk", "peak kappa (solver definition)")):
        f = out[nm]
        if f is None:
            print(f"--- refit, {lab}: FAILED (fewer than 3 corners)")
            continue
        res = np.array([(r[f"vc_{nm}"] - r["v_m"]) * K for r in cl])
        fin = np.isfinite(res)
        print(f"--- refit over {len(cl)} clean apexes, {lab}: mu {f.mu:.3f} "
              f"[{f.mu_lo:.3f}, {f.mu_hi:.3f}]  q_l {f.q_l:.3f} [{f.q_l_lo:.3f}, "
              f"{f.q_l_hi:.3f}]  R^2 {f.r2:.3f}; v_c - v_meas median "
              f"{_med_inf(res):+.1f}, median |.| {_med_inf(np.abs(res)):.1f}, max |.| "
              f"(finite) {np.max(np.abs(res[fin])) if fin.any() else np.nan:.1f} km/h; "
              f"flat under this fit: {int((~fin).sum())}")
    base = [(r["vc_fit"] - r["v_m"]) * K for r in cl]
    print(f"--- committed fit on the same apexes: v_c - v_meas median {_med(base):+.1f}, "
          f"median |.| {_med(np.abs(base)):.1f} km/h")

    if not gate:
        print("predictions not judged (correctness gate failed)")
        return
    fast = [r for r in cl if r["v_m"] * K > FAST_KMH]
    nofit = [r for r in fast if r["fit"] != "used"]
    q1 = out["n_used"] <= Q1_MAX_USED and len(nofit) >= 0.5 * len(fast) and len(fast) > 0
    print(f"Q1 fit corners {out['n_used']} (<= {Q1_MAX_USED}); fast clean apexes without "
          f"a fit sample {len(nofit)}/{len(fast)} (>= half): {_pm(q1)}")
    slow = [r for r in cl if r["v_m"] * K < HAIRPIN_MAX_KMH]
    if slow:
        hp = min(slow, key=lambda r: r["v_m"])
        d_hp = abs(hp["kpk_4"] - hp["kpk_1"]) / hp["kpk_1"]
        print(f"Q2 hairpin ({hp['apex']:.0f} m) kappa_peak change x1 -> x4 {100 * d_hp:.1f} % "
              f"(<= {100 * Q2_HAIRPIN_REL:.0f} %): {_pm(d_hp <= Q2_HAIRPIN_REL)}")
    else:
        print("Q2 no clean apex below the hairpin speed: PREDICTION MISSED")
    drop = _med([(r["kpk_1"] - r["kpk_4"]) / r["kpk_1"] for r in cl])
    q3 = drop < Q3_MEDIAN_DROP
    print(f"Q3 median kappa_peak drop x1 -> x4 {100 * drop:.1f} % (< "
          f"{100 * Q3_MEDIAN_DROP:.0f} %): {_pm(q3)}")
    mds = _med(np.abs([r["ds"] for r in cl]))
    mrat = _med([r["ratio"] for r in cl])
    q4 = mds <= Q4_DS_M and mrat >= Q4_RATIO
    print(f"Q4 median |s(v_min) - s(kappa_peak)| {mds:.1f} m (<= {Q4_DS_M:g}), median "
          f"kappa(v_min)/kappa_peak {mrat:.2f} (>= {Q4_RATIO}): {_pm(q4)}")
    f = out["refit_pk"]
    if f is not None:
        rp = _med_inf(np.abs([(r["vc_refit_pk"] - r["v_m"]) * K for r in cl]))
        q5 = rp <= Q5_RESID_KMH and f.q_l >= Q5_QL_FACTOR * inp["q_l"]
        print(f"Q5 solver-definition refit median |v_c - v_meas| {rp:.1f} km/h (<= "
              f"{Q5_RESID_KMH:g}), q_l' {f.q_l:.2f} vs {Q5_QL_FACTOR} x {inp['q_l']:.2f}: "
              f"{_pm(q5)}")
    else:
        q5 = False
        print("Q5 refit failed: PREDICTION MISSED")
    v = []
    if q1 and q5:
        v.append("SET")
    if (not q3) or (not q5):
        v.append("GEOMETRY")
    if not q4:
        v.append("LOCATION")
    print(f"VERDICT (registered rule): {' + '.join(v) if v else 'none of the three'}")


# ---------------------------------------------------------------------------- figures
def make_figures(inp, out, partial):
    lab = " [PARTIAL]" if partial else ""
    K = MS_TO_KMH
    L = inp["L"]
    sm = np.asarray(inp["s_meas"], float)
    figA, ax = plt.subplots(figsize=(13, 5.5))
    cols = dict(zip(SMOOTH_FACTORS, ("tab:purple", "tab:blue", "tab:green", "tab:olive")))
    for f, (_, sf, kf) in inp["kv"].items():
        o = np.argsort(np.mod(sf, L))
        ax.plot(np.mod(sf, L)[o] / 1e3, np.abs(kf)[o], color=cols.get(f, "0.5"), lw=0.9,
                label=f"|kappa| spline, smoothing x{f:g}")
    for r in out["rows"]:
        ax.axvline(r["apex"] / 1e3, color="0.75", lw=0.6, ls=":")
        if r["clean"]:
            ax.plot(r["apex"] / 1e3, r["k_req"], "kv", ms=7)
    ax.plot([], [], "kv", label="kappa the measured minimum requires at the fit")
    gaps = np.diff(np.r_[np.sort(np.mod(sm, L)), np.sort(np.mod(sm, L))[0] + L])
    k = np.argmax(gaps)
    ss = np.sort(np.mod(sm, L))
    ax.axvspan(ss[k] / 1e3, min(ss[k] + gaps[k], L) / 1e3, color="0.9",
               label="no measured samples")
    ax.set_xlabel("arc length s [km]")
    ax.set_ylabel("|kappa| [1/m]")
    ax.set_ylim(0, None)
    ax.set_title(f"Corner-speed diagnosis: curvature vs the curvature the measured corner "
                 f"speeds require (R26 Suzuka Q){lab}")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, alpha=0.3)
    figA.tight_layout()
    outA = HERE / "corner_speed_diag_validation.png"
    figA.savefig(outA, dpi=130)

    cl = out["clean_rows"]
    figB, (axv, axq) = plt.subplots(2, 1, figsize=(13, 8), sharex=True)
    x = np.arange(len(cl))
    w = 0.2
    series = [("measured minimum", [r["v_m"] * K for r in cl], "0.3"),
              ("v_c, committed fit", [r["vc_fit"] * K for r in cl], "tab:red"),
              ("v_c, refit kappa@v_min", [r.get("vc_refit_def", np.nan) * K for r in cl],
               "tab:orange"),
              ("v_c, refit peak kappa", [r.get("vc_refit_pk", np.nan) * K for r in cl],
               "tab:blue")]
    for i, (nm, y, c) in enumerate(series):
        y = np.asarray(y, float)
        y = np.where(np.isfinite(y), y, np.nan)        # flat under a fit: no bar
        axv.bar(x + (i - 1.5) * w, np.nan_to_num(y), w, color=c, label=nm)
    axv.set_ylabel("corner speed [km/h]")
    axv.set_title(f"Per clean corner: measured minimum vs the point-mass corner speed{lab}")
    axv.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=8)
    axv.grid(True, axis="y", alpha=0.3)
    axq.bar(x, [r["ql_i"] for r in cl], 0.5, color="tab:green")
    axq.axhline(inp["q_l"], color="tab:red", lw=1.2, label=f"fitted q_l {inp['q_l']:.2f}")
    axq.set_ylabel("implied q_l [kg/m] (mu fixed)")
    axq.set_xticks(x)
    axq.set_xticklabels([f"{r['apex']:.0f} m\n{r['fit']}" for r in cl], fontsize=7)
    axq.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=8)
    axq.grid(True, axis="y", alpha=0.3)
    figB.tight_layout()
    outB = HERE / "corner_speed_diag_engineering.png"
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