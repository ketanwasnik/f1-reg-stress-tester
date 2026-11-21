"""Decision 24b: multi-lap fused geometry for R26 Suzuka Q, gated on published g-limits.
NOT switched in (plot_gate1_qss.build_world is unchanged).

Why. The single 4 Hz lap's curvature peaks are noisy (corner_speed_diag: hairpin peak
+-22 % with the smoothing; 7.5 g implied lateral at T1), and a grip fit on them turns
unphysical (grip_fit_peak run 2: ~9.5 g lateral, ~9.9 g braking at 300 km/h). Pooling
every driver's fastest lap (world/fusion.py) cuts curvature noise; this script measures
whether that is enough for a physical grip fit. STOP RULE (24b): one geometry build;
if the gate fails, option (a) -- disclose, move to breadth.

Pipeline (no solve):
  laps       openf1.load_session_laps_xy: each driver's fastest Q lap within 102 % of
             the pole lap (FAST_WITHIN)
  fused      fusion.fuse_traces(laps, reference = the pole lap's own spline)
  world      build_world with the fused curve in place of the single-lap spline: same
             raw-point axis (the pole lap's), so aligned telemetry, fit and solvers
             are unchanged downstream (fused_world below)
  refit      aero.build_apex_samples on the fused world (decision 23a's consistent
             definition), aero.fit_corner_grip; q_d re-closed at the step-4 trap
  three-pass at the refit (mu, q_l, q_d) on the fused world

Gate (registered; published F1 g-figures: lateral up to ~6-6.5 g, braking ~5.5-6 g --
Wikipedia "Formula One car"; Autosport "the complicated art of F1 braking"; f1-fansite
"g-force"; recorded in grip_fit_peak.py):
  G1 implied lateral v_meas^2 |kappa_pk| / g <= G_LIM at every clean measured corner
     minimum (fused peak kappa)
  G2 refit braking capability at 300 km/h, mu (g + q_l v^2 / m) / g <= G_LIM
  G3 three-pass (refit, fused world) peak lateral v^2 |kappa| / g <= G_LIM
  GATE PASS iff G1, G2 and G3 pass -> stage 2 (switch world + fit + q_d; re-solve
  scope = decision 25). Else option (a).
Anti-gaming check (fusion.py's known bias: an over-read sigma over-smooths, which
UNDER-reads curvature peaks and makes G1-G3 easier): the pooled points' lateral
residuals about the fused line are binned (BIN_M); a bin is CUT if |mean| > 3 SE and
> CUT_FLOOR_M. B1: no bin containing a clean apex is CUT -- else the gate is not
judged (verdict blocked: the fused line is cutting corners).

Correctness (PASS / FAIL): C1 the reference world reproduces the committed fit (mu
1.6575, q_l 3.3234, 1e-4); C2 three-pass at the committed values on the reference
world reproduces 91.781 s (1 ms); C3 fused lap length within 0.5 % of the reference's;
C4 >= 8 laps fused.
A-priori (Rule 13):
  F1 laps within 102 %: 10-20
  F2 sigma_lat 0.4-1.5 m
  F3 hairpin kappa_peak change, fused smoothing x1 -> x4: <= 10 % (single lap 21.7 %)
  F4 T1 implied lateral at the fused peak < 7.52 g (the single-lap value)
  F5 refit leave-one-out median |error| <= 20 km/h
  F6 three-pass lap at the refit, fused world, in [86, 92] s (measured 88.78)
  F7 G1-G3 all pass (the gate itself -- my expectation, not certain)
  F8 B1 FAILS at >= 1 clean apex. Registered from the sandbox before the run: on the
     analytic track a 16-lap pool cut tight sections by up to 0.79 m (13 bins) at the
     default smoothing -- a global smoothing level under-fits where curvature changes
     fastest. A cut of delta over an apex of half-width w lowers the peak curvature
     ~2 delta / w^2 (0.5 m over 30 m: ~1.1e-3 1/m, ~7 % at T1, ~0.5 g), so B1 is not
     relaxed: if it fails, the 4 Hz data cannot pin corner shape well enough for this
     gate, and that is the finding (option a).

RESULT (21 Nov 2026; recorded, Rule 17). C1-C4 PASS. 14 laps (102 % of pole), 4665
  pooled points. sigma_lat 0.050 m (F2 MISSED: predicted 0.4-1.5); every residual bin
  within 0.10 m (B1 PASS, F8 MISSED -- trivially: the points have almost no scatter).
  Refit mu 1.064 [-1.36, 2.38], q_l 10.67 [-41, 106]: not identified; LOO median 86.7
  km/h (F5 MISSED); three-pass 81.890 s (F6 MISSED); 10 windows.
  G1 9.40 g (2275 m: fused peak 0.0213 vs single 0.0141), G2 11.51 g, G3 12.42 g:
  GATE FAIL -> option (a) (stop rule: no further geometry build).
  Reading. 5 cm lateral scatter across 14 drivers' fastest laps is not physical --
  their racing lines differ by metres in places. The OpenF1 x/y of different cars lie
  on (almost) one common path: the position feed appears to be referenced to a
  common track model, not independent per-car GPS. The fusion's premise (independent
  per-lap noise that averages out, docstring of world/fusion.py) therefore fails: with
  sigma ~0, s_f ~0 and the spline nearly interpolates that path, so its curvature
  peaks are the path's own discretisation, not averaged out (some peaks rise: 2275 m
  +51 %, 1691 m +28 %). Pooling cannot add curvature information the feed does not
  carry. The single-lap curvature limit is a property of the data source; a better
  geometry needs a different source (a surveyed centreline / circuit map), not more
  laps. Inference, not proven: the 0.05 m figure is measured; "referenced to a common
  track model" is the most plausible cause.

Two graphs (Rule 14), into scripts/:
  fused_geometry_validation.png   |kappa|(s): single lap vs fused, with the kappa each
                                  measured corner minimum needs at G_LIM lateral; the
                                  residual-bin means below (CUT bins marked)
  fused_geometry_engineering.png  three-pass v(s): committed (single-lap world) vs
                                  refit (fused world) vs measured; lateral g along it

Run:  .venv\\Scripts\\python scripts\\fused_geometry_suzuka.py > data\\fused_geometry.txt
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.hazard.windows import GAP_FACTOR, corner_speed
from stresstest.physics import aero
from stresstest.physics.grip import G_STD
from stresstest.world.fusion import dense_reference, project_onto

HERE = Path(__file__).resolve().parent
K = 3.6
FAST_WITHIN = 1.02
G_LIM = 6.5                         # published peak lateral / braking, g (see docstring)
V_BRAKE = 300.0 / 3.6               # m/s, G2 reference speed
BIN_M, CUT_FLOOR_M, CUT_SE = 25.0, 0.3, 3.0
APEX_HALF_M = aero.APEX_HALF_M
SMOOTH_SENS = (1.0, 2.0, 4.0)

REF_MU, REF_QL, REF_LAP = 1.6575, 3.3234, 91.781
F1_N, F2_SIG, F3_REL, F4_T1, F5_LOO, F6_LAP = (10, 20), (0.4, 1.5), 0.10, 7.52, 20.0, (86.0, 92.0)


# ----------------------------------------------------------------------------- world
def fused_world(trace, geo, r_corner, min_straight, elev_smooth_per_point):
    """build_world with geo (a TrackGeometry on the pole lap's start) in place of the
    single-lap spline: identical keys and raw-point axis."""
    from stresstest.world.geometry import arc_length, elevation_grade
    from stresstest.world.segment import segment_track
    x, y, z = trace.x, trace.y, trace.z
    n = len(x)
    segs = segment_track(geo.s, geo.kappa, r_corner=r_corner, min_straight=min_straight)
    s_raw = arc_length(x, y)
    _, _, theta_raw = elevation_grade(s_raw, z, smooth=elev_smooth_per_point * n)
    scale = s_raw[-1] / geo.s[-1]
    kappa_on_raw = np.interp(s_raw, geo.s * scale, geo.kappa)
    return dict(geo=geo, corners=[sg for sg in segs if sg.kind == "corner"],
                s_raw=s_raw, theta_raw=theta_raw, kappa_on_raw=kappa_on_raw,
                scale=scale, lap_length=float(s_raw[-1]))


# ----------------------------------------------------------------------------- inputs
def load_inputs():
    from collocate_gate1 import collo_world
    from fit_gate1_drag import pick_trap, solve_qd
    from hazard_windows_suzuka import build_windows
    from plot_gate1_qss import (COUNTRY, DS_MESH, ELEV_SMOOTH_PER_POINT, MIN_STRAIGHT,
                                Q_D_PROVISIONAL, R_CORNER, RULE_VERSION, SESSION, YEAR,
                                _scaled_bounds, build_gears, fit_grip, held_value_mask,
                                make_closures, resample)
    from stresstest.hazard.windows import hazard_windows
    from stresstest.physics import qss
    from stresstest.rulebook.loader import load_rulebook
    from stresstest.world.align import align_car_data
    from stresstest.world.fusion import fuse_traces
    from stresstest.world.openf1 import (load_car_data, load_fastest_lap_xy,
                                         load_session_laps_xy)

    b = build_windows()
    w_ref, m = b["world"], b["m"]
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    laps = load_session_laps_xy(YEAR, COUNTRY, SESSION, within=FAST_WITHIN)
    car = load_car_data(YEAR, COUNTRY, SESSION)
    rb = load_rulebook(RULE_VERSION)
    aligned = align_car_data(trace, car)
    bad = held_value_mask(aligned.speed)
    grip0 = fit_grip(w_ref, aligned, m)
    sched, _ = build_gears(car, trace)
    drive_force_at, deploy_dc_at = make_closures(rb, sched)

    xy = [(lp.x, lp.y) for lp in laps]
    fused = {f: fuse_traces(xy, w_ref["geo"], smooth_factor=f) for f in SMOOTH_SENS}
    w_fu = fused_world(trace, fused[1.0].geo, R_CORNER, MIN_STRAIGHT, ELEV_SMOOTH_PER_POINT)
    L = w_ref["lap_length"]
    sa, va = aligned.s[~bad], aligned.speed[~bad]
    ss = np.sort(np.mod(sa, L))
    gap_tol = GAP_FACTOR * float(np.median(np.diff(np.r_[ss, ss[0] + L])))
    bounds = [_scaled_bounds(sg, w_fu["scale"]) for sg in w_fu["corners"]]
    samples = aero.build_apex_samples(bounds, w_fu["s_raw"], w_fu["kappa_on_raw"],
                                      w_fu["theta_raw"], sa, va, aligned.throttle[~bad],
                                      aligned.brake[~bad], L, gap_tol)
    i_t, s_star, v_star = pick_trap(aligned, bad)
    th_star = float(np.interp(s_star, w_ref["s_raw"], w_ref["theta_raw"]))
    f_star = float(drive_force_at(v_star, i_t))

    def three_pass(world, mu, q_l, q_d):
        s_u, k_u, th_u, _, _ = resample(world, aligned, bad, DS_MESH)
        r = qss.solve_qss(s_u, k_u, th_u, m, mu, q_l, q_d, drive_force_at, deploy_dc_at,
                          lap_length=L)
        return r.s, r.v, r.lap_time_s, k_u

    def windows(world, mu, q_l):
        from stresstest.world.segment import segment_track
        segs = segment_track(world["geo"].s, world["geo"].kappa, r_corner=R_CORNER,
                             min_straight=MIN_STRAIGHT)
        s_c, _, _, _ = collo_world(world, 6.0)
        w, _, _ = hazard_windows(segs, s_c, L, m=m, mu=mu, q_l=q_l, s_meas=b["s_meas"],
                                 v_meas=b["v_meas"], g=G_STD, r_detect=R_CORNER,
                                 scale=world["scale"])
        return len(w)

    kraw = {f: np.interp(w_ref["s_raw"], fused[f].geo.s * (w_ref["s_raw"][-1] /
                                                           fused[f].geo.s[-1]),
                         fused[f].geo.kappa) for f in SMOOTH_SENS}
    return dict(m=m, L=float(L), grip0=grip0, laps=[(lp.driver_number, lp.lap_duration,
                                                    lp.n_raw) for lp in laps],
                xy=xy, fused=fused[1.0], kraw_sens=kraw, w_ref=w_ref, w_fu=w_fu,
                samples=samples, bounds=bounds, s_meas=b["s_meas"], v_meas=b["v_meas"],
                gap_tol=gap_tol, apexes=sorted({float(w.apex_in) for w in b["wins"]}),
                q_d0=float(Q_D_PROVISIONAL), three_pass=three_pass,
                qd=lambda q_l: float(solve_qd(f_star, m, v_star, th_star, q_l)),
                windows=windows)


# --------------------------------------------------------------------------- analysis
def _cyc(a, b, L):
    return (np.asarray(a, float) - b + L / 2.0) % L - L / 2.0


def _clean_min(sm, vm, a, L, gap_tol):
    d = _cyc(sm, a, L)
    nb = np.abs(d) <= APEX_HALF_M
    if nb.sum() < 3:
        return np.nan
    gaps = np.diff(np.r_[-APEX_HALF_M, np.sort(d[nb]), APEX_HALF_M])
    return float(np.min(vm[nb])) if gaps.max() <= gap_tol else np.nan


def residual_bins(xy, geo):
    """Lateral residuals of all pooled points about the fused line, binned by s.
    Returns centres, mean, se, n, cut flags."""
    ref = dense_reference(geo)
    Lf = ref[5]
    s_all, e_all = [], []
    for x, y in xy:
        s, e = project_onto(x, y, ref)
        s_all.append(s)
        e_all.append(e)
    s = np.concatenate(s_all)
    e = np.concatenate(e_all)
    edges = np.arange(0.0, Lf + BIN_M, BIN_M)
    idx = np.clip(np.digitize(s, edges) - 1, 0, len(edges) - 2)
    nb = len(edges) - 1
    mean, se, cnt = np.full(nb, np.nan), np.full(nb, np.nan), np.zeros(nb, int)
    for i in range(nb):
        ei = e[idx == i]
        cnt[i] = ei.size
        if ei.size >= 3:
            mean[i] = ei.mean()
            se[i] = ei.std(ddof=1) / np.sqrt(ei.size)
    cut = (np.abs(mean) > CUT_SE * se) & (np.abs(mean) > CUT_FLOOR_M)
    return 0.5 * (edges[:-1] + edges[1:]), mean, se, cnt, cut, Lf


def analyse(inp):
    m, L, g0 = inp["m"], inp["L"], inp["grip0"]
    out = dict(checks={}, notes=[])
    ck = out["checks"]
    w_ref, w_fu = inp["w_ref"], inp["w_fu"]
    fu = inp["fused"]

    ck["C1"] = abs(g0.mu - REF_MU) <= 1e-4 and abs(g0.q_l - REF_QL) <= 1e-4
    s0_, v0_, lap0, k0_ = inp["three_pass"](w_ref, g0.mu, g0.q_l, inp["q_d0"])
    ck["C2"] = abs(lap0 - REF_LAP) <= 1e-3
    ck["C3"] = abs(fu.geo.s[-1] - w_ref["geo"].s[-1]) <= 5e-3 * w_ref["geo"].s[-1]
    ck["C4"] = fu.n_laps >= 8
    out.update(lap0=lap0, s_tp=s0_, v_tp0=v0_)

    # residual bins (anti-gaming)
    c, mean, se, cnt, cut, Lf = residual_bins(inp["xy"], fu.geo)
    out["bins"] = dict(c=c, mean=mean, se=se, cnt=cnt, cut=cut, Lf=Lf)
    sc = Lf / L                                   # raw axis -> fused axis
    apex_bins = [int(np.clip((a * sc) // BIN_M, 0, len(c) - 1)) for a in inp["apexes"]]

    # per clean apex: peak kappa (raw grid, single vs fused), implied lateral g
    s_raw = w_ref["s_raw"]
    sm, vm = np.asarray(inp["s_meas"], float), np.asarray(inp["v_meas"], float)
    rows = []
    for a, ib in zip(inp["apexes"], apex_bins):
        on = np.abs(_cyc(s_raw, a, L)) <= APEX_HALF_M
        v = _clean_min(sm, vm, a, L, inp["gap_tol"])
        r = dict(apex=a, v=v, cut=bool(cut[ib]), bin_mean=float(mean[ib]),
                 k_ref=float(np.max(np.abs(w_ref["kappa_on_raw"][on]))),
                 k_fu=float(np.max(np.abs(w_fu["kappa_on_raw"][on]))))
        for f, kr in inp["kraw_sens"].items():
            r[f"k_{f:g}"] = float(np.max(np.abs(kr[on])))
        r["g_ref"] = v ** 2 * r["k_ref"] / G_STD
        r["g_fu"] = v ** 2 * r["k_fu"] / G_STD
        rows.append(r)
    out["rows"] = rows
    clean = [r for r in rows if np.isfinite(r["v"])]

    # refit on the fused world
    smp = inp["samples"]
    used = [x for x in smp if not x.flat]
    out["counts"] = {k: sum(x.reason == k for x in smp)
                     for k in ("ok", "flat", "brake", "unmeasured", "no-node")}
    fit = aero.fit_corner_grip(smp, m) if len(used) >= 3 else None
    out["fit"] = fit
    loo = []
    for i, x in enumerate(used):
        rest = [y for j, y in enumerate(used) if j != i]
        try:
            fi = aero.fit_corner_grip(rest, m, n_boot=20) if len(rest) >= 3 else None
        except ValueError:
            fi = None
        loo.append(dict(s=x.s, v=x.v, v_loo=(float(corner_speed(abs(x.kappa), m, fi.mu,
                                                                fi.q_l, G_STD))
                                             if fi is not None else np.nan)))
    out["loo"] = loo
    if fit is not None:
        q_d = inp["qd"](fit.q_l)
        s1_, v1_, lap1, k1_ = inp["three_pass"](w_fu, fit.mu, fit.q_l, q_d)
        out.update(q_d=q_d, lap1=lap1, v_tp1=v1_,
                   g_brake=fit.mu * (G_STD + fit.q_l * V_BRAKE ** 2 / m) / G_STD,
                   g_lat_tp=v1_ ** 2 * np.abs(k1_) / G_STD,
                   n_win=inp["windows"](w_fu, fit.mu, fit.q_l))
        mins = []
        for r in clean:
            nb = np.abs(_cyc(s1_, r["apex"], L)) <= APEX_HALF_M
            mins.append((float(np.min(v1_[nb])) - r["v"]) * K)
        out["min_err"] = np.array(mins)
    out["g_lat_tp0"] = v0_ ** 2 * np.abs(k0_) / G_STD
    out["clean"] = clean
    return out


# ----------------------------------------------------------------------------- report
def _pf(x):
    return "PASS" if x else "FAIL"


def _pm(x):
    return "PASS" if x else "PREDICTION MISSED"


def report(inp, out):
    ck = out["checks"]
    fu, fit = inp["fused"], out["fit"]
    print("=== decision 24b: fused geometry, R26 Suzuka Q (NOT switched in) ===")
    print(f"laps fused {fu.n_laps} (within {FAST_WITHIN:g} x pole): "
          + ", ".join(f"#{d} {t:.3f}s/{n}pts" for d, t, n in inp["laps"]))
    print(f"pooled points {fu.n_points}, sigma_lat {fu.sigma_lat:.3f} m, s_f {fu.smooth:.0f}; "
          f"L fused {fu.geo.s[-1]:.1f} m vs single {inp['w_ref']['geo'].s[-1]:.1f} m")
    for c in ("C1", "C2", "C3", "C4"):
        print(f"{c} {_pf(ck[c])}")
    gate_ok = all(ck.values())
    if not gate_ok:
        print("!! a correctness check FAILED -> verdicts blocked; data below is PARTIAL")
    bn = out["bins"]
    print(f"--- residual bins ({BIN_M:g} m): {int(np.sum(bn['cut']))} CUT of "
          f"{int(np.sum(np.isfinite(bn['mean'])))} (|mean| > {CUT_SE:g} SE and > "
          f"{CUT_FLOOR_M} m); max |mean| {np.nanmax(np.abs(bn['mean'])):.2f} m")
    print("--- per apex: v_meas km/h | peak |kappa| single / fused (x1, x2, x4) | "
          "implied lateral g single / fused | bin mean offset (points - fused) m")
    for r in out["rows"]:
        print(f"   {r['apex']:6.0f}  {r['v'] * K:6.1f}  {r['k_ref']:.5f} / {r['k_1']:.5f} "
              f"{r['k_2']:.5f} {r['k_4']:.5f}  {r['g_ref']:5.2f} / {r['g_fu']:5.2f}  "
              f"{r['bin_mean']:+.2f} {'CUT' if r['cut'] else 'ok'}")
    print(f"--- refit samples {out['counts']}")
    if fit is not None:
        print(f"--- refit (fused world): mu {fit.mu:.4f} [{fit.mu_lo:.3f}, {fit.mu_hi:.3f}] "
              f"q_l {fit.q_l:.4f} [{fit.q_l_lo:.3f}, {fit.q_l_hi:.3f}] R^2 {fit.r2:.3f} "
              f"n {fit.n}; q_d {inp['q_d0']} -> {out['q_d']:.4f}")
        print(f"--- three-pass: committed/single {out['lap0']:.3f} s -> refit/fused "
              f"{out['lap1']:.3f} s (measured 88.78); windows -> {out['n_win']}; "
              f"corner minima (model - meas) median {np.median(out['min_err']):+.1f}, "
              f"|.| {np.median(np.abs(out['min_err'])):.1f} km/h")
        print("--- leave-one-out (km/h): " + "  ".join(
            f"{x['s']:.0f}: {x['v'] * K:.0f}/{x['v_loo'] * K:.0f}" for x in out["loo"]))

    if not gate_ok or fit is None:
        print("gate and predictions not judged (correctness gate failed)")
        return
    clean = out["clean"]
    b1 = not any(r["cut"] for r in clean)
    print(f"B1 no clean-apex bin CUT: {_pf(b1)}"
          + ("" if b1 else "  (cut at " + ", ".join(f"{r['apex']:.0f} m {r['bin_mean']:+.2f}"
                                                   for r in clean if r["cut"]) + ")"))
    nc = "" if b1 else "  [not counted: B1 failed]"
    g1 = max(r["g_fu"] for r in clean)
    p_g1 = g1 <= G_LIM
    p_g2 = out["g_brake"] <= G_LIM
    g3 = float(np.max(out["g_lat_tp"]))
    p_g3 = g3 <= G_LIM
    print(f"G1 max implied lateral at measured minima (fused) {g1:.2f} g (<= {G_LIM}): "
          f"{_pf(p_g1)}{nc}")
    print(f"G2 refit braking at 300 km/h {out['g_brake']:.2f} g (<= {G_LIM}): "
          f"{_pf(p_g2)}{nc}")
    print(f"G3 three-pass peak lateral (refit, fused) {g3:.2f} g (<= {G_LIM}; committed/"
          f"single {np.max(out['g_lat_tp0']):.2f}): {_pf(p_g3)}{nc}")
    if b1:
        gate = p_g1 and p_g2 and p_g3
        print(f"GATE (24b): {'PASS -> stage 2' if gate else 'FAIL -> option (a)'}")
    else:
        gate = False
        print("GATE (24b): NOT JUDGED -- the fused line cuts corners at a clean apex")
    n = fu.n_laps
    print(f"F1 laps {n} in {F1_N}: {_pm(F1_N[0] <= n <= F1_N[1])}")
    print(f"F2 sigma {fu.sigma_lat:.3f} m in {F2_SIG}: "
          f"{_pm(F2_SIG[0] <= fu.sigma_lat <= F2_SIG[1])}")
    hp = min(clean, key=lambda r: r["v"])
    d3 = abs(hp["k_4"] - hp["k_1"]) / hp["k_1"]
    print(f"F3 hairpin ({hp['apex']:.0f} m) fused kappa_peak x1 -> x4 {100 * d3:.1f} % (<= "
          f"{100 * F3_REL:.0f} %): {_pm(d3 <= F3_REL)}")
    t1 = clean[0]
    print(f"F4 T1 ({t1['apex']:.0f} m) implied lateral fused {t1['g_fu']:.2f} g (< {F4_T1}): "
          f"{_pm(t1['g_fu'] < F4_T1)}")
    lo = np.nanmedian([abs(x["v_loo"] - x["v"]) * K for x in out["loo"]])
    print(f"F5 leave-one-out median {lo:.1f} km/h (<= {F5_LOO:g}): {_pm(lo <= F5_LOO)}")
    print(f"F6 three-pass {out['lap1']:.3f} s in {F6_LAP}: "
          f"{_pm(F6_LAP[0] <= out['lap1'] <= F6_LAP[1])}")
    print(f"F7 G1-G3 pass: {_pm(p_g1 and p_g2 and p_g3)}")
    print(f"F8 B1 fails at >= 1 clean apex: {_pm(not b1)}")


# ---------------------------------------------------------------------------- figures
def make_figures(inp, out, partial):
    lab = " [PARTIAL]" if partial else ""
    w_ref, w_fu, L = inp["w_ref"], inp["w_fu"], inp["L"]
    figA, (ax, axb) = plt.subplots(2, 1, figsize=(13, 7.5), sharex=True,
                                   gridspec_kw={"height_ratios": [2.2, 1]})
    ax.plot(w_ref["s_raw"] / 1e3, np.abs(w_ref["kappa_on_raw"]), color="0.6", lw=0.9,
            label="single lap (committed)")
    ax.plot(w_fu["s_raw"] / 1e3, np.abs(w_fu["kappa_on_raw"]), color="tab:blue", lw=1.2,
            label=f"fused, {inp['fused'].n_laps} laps")
    fit = out.get("fit")
    for r in out["clean"]:
        k_need = G_LIM * G_STD / r["v"] ** 2
        ax.plot(r["apex"] / 1e3, k_need, "v", color="tab:red", ms=7)
    ax.plot([], [], "v", color="tab:red", label=f"|kappa| at which the measured minimum is "
            f"{G_LIM} g lateral")
    ax.set_ylabel("|kappa| [1/m]")
    ax.set_ylim(0, None)
    ax.set_title(f"Fused vs single-lap curvature, R26 Suzuka Q (peaks above a red "
                 f"marker imply > {G_LIM} g){lab}")
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, alpha=0.3)
    bn = out["bins"]
    sc = L / bn["Lf"]
    axb.axhline(0, color="0.5", lw=0.8)
    axb.errorbar(bn["c"] * sc / 1e3, bn["mean"], yerr=CUT_SE * bn["se"], fmt=".",
                 color="tab:blue", ms=3, lw=0.6, label=f"bin mean +- {CUT_SE:g} SE")
    cu = bn["cut"]
    axb.plot(bn["c"][cu] * sc / 1e3, bn["mean"][cu], "x", color="tab:red", ms=7,
             label="CUT (systematic offset)")
    for r in out["clean"]:
        axb.axvline(r["apex"] / 1e3, color="0.8", lw=0.6, ls=":")
    axb.set_ylabel("points - fused line [m]")
    axb.set_xlabel("arc length s [km]")
    axb.legend(loc="upper right", fontsize=8)
    axb.grid(True, alpha=0.3)
    figA.tight_layout()
    outA = HERE / "fused_geometry_validation.png"
    figA.savefig(outA, dpi=130)

    figB, (axv, axg) = plt.subplots(2, 1, figsize=(13, 7.5), sharex=True,
                                    gridspec_kw={"height_ratios": [2, 1]})
    sm, vm = np.asarray(inp["s_meas"], float), np.asarray(inp["v_meas"], float)
    o = np.argsort(np.mod(sm, L))
    axv.plot(np.mod(sm, L)[o] / 1e3, vm[o] * K, ".", color="0.3", ms=2.5,
             label="measured")
    axv.plot(out["s_tp"] / 1e3, out["v_tp0"] * K, color="tab:red", lw=1.0,
             label=f"three-pass, committed fit, single lap ({out['lap0']:.2f} s)")
    if "v_tp1" in out:
        axv.plot(out["s_tp"] / 1e3, out["v_tp1"] * K, color="tab:blue", lw=1.2,
                 label=f"three-pass, refit, fused ({out['lap1']:.2f} s)")
    axv.set_ylabel("speed [km/h]")
    axv.set_title(f"Three-pass lap on the fused geometry vs measured{lab}")
    axv.legend(loc="lower right", fontsize=8)
    axv.grid(True, alpha=0.3)
    axg.plot(out["s_tp"] / 1e3, out["g_lat_tp0"], color="tab:red", lw=0.9,
             label="lateral g, committed / single")
    if "g_lat_tp" in out:
        axg.plot(out["s_tp"] / 1e3, out["g_lat_tp"], color="tab:blue", lw=1.0,
                 label="lateral g, refit / fused")
    if fit is not None:
        axg.axhline(out["g_brake"], color="tab:blue", lw=0.8, ls="--",
                    label=f"refit braking capability at 300 km/h ({out['g_brake']:.1f} g)")
    axg.axhline(G_LIM, color="k", lw=1.0, label=f"published limit {G_LIM} g")
    axg.set_ylabel("g")
    axg.set_xlabel("arc length s [km]")
    axg.legend(loc="upper right", fontsize=8)
    axg.grid(True, alpha=0.3)
    figB.tight_layout()
    outB = HERE / "fused_geometry_engineering.png"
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