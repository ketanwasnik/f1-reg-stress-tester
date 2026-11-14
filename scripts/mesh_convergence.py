"""Gate 1 step 5 / Rule 26: mesh convergence of the collocation lap, judged against a
measured solver-noise floor (2026 Suzuka Q; rule version = plot_gate1_qss.RULE_VERSION).

Why a noise floor: the OCP is non-convex (bang-bang deploy, many switch structures)
and the objective trades lap time against the eps switching penalty, so IPOPT lands on
slightly different local optima from slightly different starts. Adding only INACTIVE
constraints (the C5.2.11 torque cap, never reached: v_min 20.3 m/s > 16 m/s) moved the
8.5 MJ lap by 68 ms. A mesh step smaller than that spread cannot be told from noise, so
at every ds each recharge cap is solved twice:

  base : three-pass warm start (exactly as collocate_gate1.py)
  pert : warm-start v(s) * (1 + PERTURB_AMP * n(s)), n smooth periodic seeded noise

|T_base - T_pert| is a direct sample of the local-optimum spread. Further seeded
starts pertK (seed K, same amplitude and length) are solved by noise_floor.py; 5e
itself uses base and pert only.

Derivation (handover / chat record): Hermite-Simpson is 4th order for smooth solutions
(Betts 2010 Ch.4; Hager, Numer. Math. 87, 2000) but bang-bang switches reduce the global
error to O(h) (Betts 2010 s4.7); eps = eps_coef*h adds an O(h) switch bias by design; and
node-sampled curvature under-reads narrow kappa peaks by ~(h/2)^2/(2w^2), so a coarse
mesh has fast apexes and a fast lap -> T rises as ds falls. Richardson model
T(h) = T* + C h^p; with h = 10, 6, 4: (T10-T6)/(T6-T4) = (10^p-6^p)/(6^p-4^p).

Two modes, so the long fine-mesh solves can run in separate sittings:

  run    : solve every missing (ds, cap, start) and save one .npz each under
           data/mesh_conv/<VERSION>-<MODEL_FORM>/ (gitignored; results_dir). Existing
           results are skipped (resume). Laps of an older force model live in a
           different folder and are never reused.
  report : load all saved results, print the pre-registered judge lines, and write
           Figure A (validation: v(s) per ds vs measured, residual vs finest mesh) and
           Figure B (engineering: lap time and D-C sensitivity vs ds with noise bars)
           into scripts/ (gitignored).

Run:
  .venv\\Scripts\\python -u scripts\\mesh_convergence.py run --ds 10 > data\\mesh_ds10.txt 2>&1
  .venv\\Scripts\\python -u scripts\\mesh_convergence.py run --ds 6  > data\\mesh_ds6.txt 2>&1
  .venv\\Scripts\\python -u scripts\\mesh_convergence.py run --ds 4  > data\\mesh_ds4.txt 2>&1
  .venv\\Scripts\\python scripts\\mesh_convergence.py report
"""
import argparse
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
OUT_ROOT = HERE.parent / "data" / "mesh_conv"
OUT = OUT_ROOT / "R26"           # set per rule version in main(): results of different
VERSION = "R26"                  # versions never share (or overwrite) a folder

DS_LIST = (10.0, 6.0, 4.0)       # m; Rule 26 sweep (2 m only if 4 m is tractable)
STARTS = ("base", "pert")
PERTURB_AMP = 0.02               # +-2 % of v: a realistic warm-start error, small
                                 # enough not to push many nodes over the grip circle
PERTURB_LEN_M = 100.0            # m; correlation length of n(s) (corner scale)
PERTURB_SEED = 0                 # fixed: the perturbation is pre-registered (Rule 25)
MAX_ITER = 5000                  # as collocate_gate1.py
EPS_COEF, POLISH_RATIO = 0.3, 10.0   # kernel defaults; nominal eps_final = 0.3*h/10

# ---- a-priori (Rule 13/25), registered BEFORE the run ----
REF_DS10 = {8.5: 93.194, 4.0: 94.886}   # R26 ONLY: ds-10 base laps of the SYMMETRIC
                                        # C5.2.21 model (0.97 P_k both signs), s
SIGMA_OLD_S = {8.5: 0.080, 4.0: 0.016}  # R26 noise floor of that model (5e), s
TOTAL_BAND_S = (0.1, 0.6)               # P3: T85(4) - T85(10)
NOISE_MAX_S = 0.1                       # P5: sigma per cap
DC_DRIFT_MAX_S = 0.15                   # P6: |dT_DC(4) - dT_DC(10)|
REL_TOL = 1e-3                          # verdict: 0.1 % of the lap
DC_TOL_S = 0.05                         # verdict: D-C step tolerance floor


def results_dir(version):
    """Folder of one rule version's laps for the kernel's CURRENT force model
    (collocation.MODEL_FORM). Shared by the H1 and hazard-window drivers."""
    from stresstest.physics.collocation import MODEL_FORM
    return OUT_ROOT / f"{version}-{MODEL_FORM}"


def _fname(ds, rcap, start):
    return OUT / f"ds{ds:g}_r{rcap:g}_{start}.npz"


def smooth_periodic_noise(n_nodes, h, length_m, seed):
    """Zero-mean periodic noise on n_nodes unique nodes, Gaussian-smoothed with
    standard deviation length_m (circular convolution via FFT), scaled to max |n| = 1.
    Deterministic for a given seed."""
    rng = np.random.default_rng(seed)
    w = rng.standard_normal(n_nodes)
    k = np.fft.rfftfreq(n_nodes, d=h)                       # cycles per metre
    w = np.fft.irfft(np.fft.rfft(w) * np.exp(-2.0 * (np.pi * k * length_m) ** 2),
                     n=n_nodes)
    w -= w.mean()
    return w / np.max(np.abs(w))


def setup():
    """World, vehicle, three-pass warm start and cap tables -- the same build as
    collocate_gate1.main(), imported, not retyped."""
    from stresstest.physics import qss
    from stresstest.physics.mass import min_mass
    from stresstest.rulebook.loader import load_rulebook
    from stresstest.world.align import align_car_data
    from stresstest.world.openf1 import load_car_data, load_fastest_lap_xy
    from plot_gate1_qss import (DS_MESH, Q_D_PROVISIONAL, RULE_VERSION, SESSION, YEAR,
                                COUNTRY, build_gears, build_world, fit_grip,
                                held_value_mask, make_closures, resample)
    from collocate_gate1 import build_cap_tables, energy_rules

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
    s_u, kappa_u, theta_u, v_meas_u, span = resample(world, aligned, bad, DS_MESH)
    res = qss.solve_qss(s_u, kappa_u, theta_u, m, grip.mu, grip.q_l,
                        Q_D_PROVISIONAL, drive_force_at, deploy_dc_at,
                        lap_length=world["lap_length"])
    rules = energy_rules(rb)
    v_grid, pice, dep, tq_dep, tq_har = build_cap_tables(rb, sched)
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez(OUT / "measured.npz", s=s_u, v_meas=v_meas_u, s_3p=res.s, v_3p=res.v,
             span=np.array(span if span is not None else (np.nan, np.nan)),
             lap_3p=res.lap_time_s, L=world["lap_length"])
    print(f"=== setup: three-pass {res.lap_time_s:.3f} s, mu={grip.mu:.3f}, "
          f"N_lim={shift_rpm:.0f} ===", flush=True)
    return dict(world=world, m=m, grip=grip, res=res, q_d=Q_D_PROVISIONAL,
                soc=rules["soc_window"], ers=rules["ers_cap"], tables=dict(
                    v_grid=v_grid, pice_max_grid=pice, deploy_cap_grid=dep,
                    torque_cap_dep_grid=tq_dep, torque_cap_har_grid=tq_har))


def start_seed(start):
    """Perturbation seed of a start name: 'pert' -> PERTURB_SEED, 'pertK' -> K,
    'base' -> None (unperturbed)."""
    if start == "base":
        return None
    if start == "pert":
        return PERTURB_SEED
    if start.startswith("pert") and start[4:].isdigit():
        return int(start[4:])
    raise ValueError(f"unknown start {start!r}")


def load_best(res_dir, ds, cap):
    """Best-of-K reference at one mesh: the fastest comparable lap over EVERY saved
    start (base, pert, pertK) for one cap. Returns (dict of the .npz, start name).
    Laps of another force model raise (never paired); failed / unsuccessful solves
    and laps at a non-nominal eps are skipped. Shared by the H1 and window drivers."""
    from stresstest.physics.collocation import MODEL_FORM
    best = None
    for f in sorted(res_dir.glob(f"ds{ds:g}_r{cap:g}_*.npz")):
        d = dict(np.load(f, allow_pickle=False))
        if bool(d["failed"]):
            continue
        form = str(d["model_form"]) if "model_form" in d else None
        if form != MODEL_FORM:
            raise ValueError(f"{f.name}: model_form {form!r}, kernel {MODEL_FORM!r} "
                             f"-- re-run mesh_convergence")
        if not (bool(d["success"]) and np.isclose(float(d["eps_final"]),
                                                  EPS_COEF * float(d["h"]) / POLISH_RATIO)):
            continue
        start = f.stem.split("_", 2)[2]
        if best is None or float(d["lap"]) < float(best[0]["lap"]):
            best = (d, start)
    if best is None:
        raise FileNotFoundError(f"no ds{ds:g} results for {cap:g} MJ in {res_dir}")
    return best


def solve_one(ctx, ds, rcap, start):
    from stresstest.physics import collocation as co
    from collocate_gate1 import collo_world

    s_c, kappa_c, theta_c, L = collo_world(ctx["world"], ds)
    res = ctx["res"]
    v_warm = np.interp(s_c, res.s, res.v, period=L)
    pk_warm = np.interp(s_c, res.s, res.deploy_kw, period=L)
    h = float(s_c[1] - s_c[0])
    seed = start_seed(start)
    if seed is not None:
        n = smooth_periodic_noise(len(s_c) - 1, h, PERTURB_LEN_M, seed)
        v_warm = v_warm * (1.0 + PERTURB_AMP * np.append(n, n[0]))
    t0 = time.perf_counter()
    try:
        r = co.solve_collocation(
            s_c, kappa_c, theta_c, ctx["m"], ctx["grip"].mu, ctx["grip"].q_l,
            recharge_cap_mj=rcap, v_warm=v_warm, pk_warm=pk_warm,
            soc_window_mj=ctx["soc"], ers_abs_cap_kw=ctx["ers"], q_d=ctx["q_d"],
            polish=True,
            max_iter=MAX_ITER, verbose=False, **ctx["tables"])
    except RuntimeError as e:          # recorded, NOT retried at another eps
        wall = time.perf_counter() - t0
        np.savez(_fname(ds, rcap, start), failed=True, wall_s=wall, h=h,
                 msg=str(e)[:500])
        print(f"   ds={ds:g} R={rcap:g} {start}: FAILED after {wall/60:.1f} min",
              flush=True)
        return
    wall = time.perf_counter() - t0
    np.savez(_fname(ds, rcap, start), failed=False, wall_s=wall, h=h,
             model_form=co.MODEL_FORM,
             s=r.s, v=r.v, E=r.E, p_k=r.p_k, lap=r.lap_time_s,
             # full solution: lets a saved ds-6 lap serve as the envelope reference
             # (warm needs p_km / f_xm; the budget needs j_reg) without a re-solve
             f_x=r.f_x, p_km=r.p_km, f_xm=r.f_xm, p_ice=r.p_ice,
             reg_penalty=r.reg_penalty, j_reg=r.j_reg,
             deploy=r.deploy_mj, harvest=r.harvest_mj,
             shadow=r.recharge_shadow_s_per_mj, eps_final=r.eps_final,
             iters=r.iters, success=r.success)
    print(f"   ds={ds:g} R={rcap:g} {start}: lap {r.lap_time_s:.3f} s  "
          f"iters {r.iters}  eps {r.eps_final:.3g}  harvest {r.harvest_mj:.2f}  "
          f"shadow {r.recharge_shadow_s_per_mj:.3f}  ({wall/60:.1f} min)", flush=True)


def run(ds_list, caps, force):
    todo = [(ds, rc, st) for ds in ds_list for rc in caps for st in STARTS
            if force or not _fname(ds, rc, st).exists()]
    if not todo:
        print("nothing to run (all results present; --force to redo)")
        return
    ctx = setup()
    for ds, rc, st in todo:
        solve_one(ctx, ds, rc, st)


# ------------------------------------------------------------------ report ----
def _load(ds, rcap, start):
    f = _fname(ds, rcap, start)
    if not f.exists():
        return None
    d = dict(np.load(f, allow_pickle=False))
    d = {k: (v.item() if np.ndim(v) == 0 else v) for k, v in d.items()}
    if not d["failed"]:
        from stresstest.physics.collocation import MODEL_FORM
        d["comparable"] = bool(np.isclose(d["eps_final"],
                                          EPS_COEF * d["h"] / POLISH_RATIO)
                               and d.get("model_form") == MODEL_FORM)
    return d


def _ok(d):
    return d is not None and not d["failed"] and d["success"] and d["comparable"]


def report(caps):
    print(f"=== mesh convergence ({VERSION}, Suzuka Q, inactive deploy, point mass) ===")
    R = {(ds, rc, st): _load(ds, rc, st) for ds in DS_LIST for rc in caps
         for st in STARTS}
    print(f"{'ds':>4} {'R':>4} {'start':>5} {'lap [s]':>9} {'iters':>6} "
          f"{'harv':>5} {'shadow':>7} {'wall':>5}  status  (wall in min)")
    for (ds, rc, st), d in R.items():
        if d is None:
            print(f"{ds:4g} {rc:4g} {st:>5}   -- not run --")
        elif d["failed"]:
            print(f"{ds:4g} {rc:4g} {st:>5}   FAILED ({d['wall_s']/60:.1f} min)")
        else:
            flag = "ok" if _ok(d) else ("NOT COMPARABLE" if not d["comparable"]
                                        else "not success")
            print(f"{ds:4g} {rc:4g} {st:>5} {d['lap']:9.3f} {d['iters']:6d} "
                  f"{d['harvest']:5.2f} {d['shadow']:7.3f} {d['wall_s']/60:5.1f}  {flag}")

    T = {k: R[k]["lap"] for k in R if _ok(R[k])}
    # P5 noise floor per cap: max |base - pert| over ds
    sigma = {}
    for rc in caps:
        dev = [abs(T[(ds, rc, "base")] - T[(ds, rc, "pert")]) for ds in DS_LIST
               if (ds, rc, "base") in T and (ds, rc, "pert") in T]
        sigma[rc] = max(dev) if dev else np.nan
        print(f"P5 noise floor R={rc:g}: sigma = {sigma[rc]*1e3:.0f} ms over "
              f"{len(dev)} pairs  (a-priori <= {NOISE_MAX_S*1e3:.0f} ms)  "
              f"{'PASS' if dev and sigma[rc] <= NOISE_MAX_S else 'FAIL/NA'}")

    # P1 (re-registered with the C5.2.21 harvest fix). The old line checked that ds 10
    # reproduced the symmetric model to 1 ms; under the fixed model it measures the
    # fix. The new force ceiling is <= the old one everywhere (harvest P/0.97 <
    # 0.97 P; deploy lower by <= 28 W), so the feasible set shrinks and the global
    # optimum cannot get faster; a different local optimum can move by the start
    # noise. Prediction: dT = T_new - T_old >= -sigma_old.
    for rc in caps:
        k = (10.0, rc, "base")
        if VERSION == "R26" and k in T and rc in REF_DS10:
            dd = T[k] - REF_DS10[rc]
            print(f"P1 ds10 fix effect R={rc:g}: {T[k]:.3f} vs symmetric "
                  f"{REF_DS10[rc]:.3f} ({dd*1e3:+.1f} ms; predicted >= "
                  f"{-SIGMA_OLD_S[rc]*1e3:.0f} ms)  "
                  f"{'PASS' if dd >= -SIGMA_OLD_S[rc] else 'PREDICTION MISSED'}")

    def tb(ds, rc):
        return T.get((ds, rc, "base"), np.nan)

    # P2-P4 on the 8.5 MJ lap
    rc0 = caps[0]
    t10, t6, t4 = tb(10.0, rc0), tb(6.0, rc0), tb(4.0, rc0)
    if np.isfinite([t10, t6, t4]).all():
        d1, d2 = t6 - t10, t4 - t6
        print(f"P2 monotone R={rc0:g}: T10 {t10:.3f} < T6 {t6:.3f} < T4 {t4:.3f}  "
              f"{'PASS' if (d1 > 0 and d2 > 0) else 'FAIL'}")
        lo, hi = TOTAL_BAND_S
        print(f"P3 total T4-T10 = {t4-t10:+.3f} s  (a-priori {lo}-{hi})  "
              f"{'PASS' if lo <= t4 - t10 <= hi else 'FAIL'}")
        print(f"P4 convergent |T4-T6| {abs(d2):.3f} < |T6-T10| {abs(d1):.3f}  "
              f"{'PASS' if abs(d2) < abs(d1) else 'FAIL'}")
        sg = sigma.get(rc0, np.nan)
        if np.isfinite(sg) and abs(d1) > 2 * sg and abs(d2) > 2 * sg and d1 * d2 > 0:
            ratio = d1 / d2
            ps = np.linspace(0.2, 4.0, 3801)
            f = (10 ** ps - 6 ** ps) / (6 ** ps - 4 ** ps)
            i = int(np.argmin(np.abs(f - ratio)))
            p = ps[i]
            if i in (0, len(ps) - 1):       # best match on the search bound: the
                print(f"   Richardson: ratio {ratio:.2f} -> order at the search bound "
                      f"(p {p:.2f}): not identified; no T* reported")
            else:
                print(f"   Richardson: ratio {ratio:.2f} -> observed order p = {p:.2f} "
                      f"(1 = switch-limited O(h), 2 = geometry O(h^2))")
                c_h = d2 / (6.0 ** p - 4.0 ** p)            # T = T* + C h^p
                t_star = t4 - c_h * 4.0 ** p
                print(f"   extrapolated T* = {t_star:.3f} s -> residual mesh error at "
                      f"ds 4 = {(t4 - t_star)*1e3:+.0f} ms (report alongside T4)")
        else:
            print("   Richardson: a difference is within 2 sigma (or sign change) -- "
                  "order p not identifiable")
    else:
        print("P2-P4: need ok base solves at ds 10, 6, 4 for R="
              f"{rc0:g}")

    # P6 + verdict on D-C (needs both caps)
    if len(caps) >= 2:
        rcA, rcB = caps[0], caps[1]
        dc = {ds: tb(ds, rcB) - tb(ds, rcA) for ds in DS_LIST}
        for ds in DS_LIST:
            print(f"   D-C dT({rcA:g}->{rcB:g} MJ) at ds {ds:g}: {dc[ds]:+.3f} s")
        if np.isfinite([dc[10.0], dc[4.0]]).all():
            drift = dc[4.0] - dc[10.0]
            print(f"P6 D-C drift ds10->4 = {drift:+.3f} s  (a-priori within "
                  f"+-{DC_DRIFT_MAX_S})  {'PASS' if abs(drift) <= DC_DRIFT_MAX_S else 'FAIL'}")
        sdc = np.hypot(sigma.get(rcA, np.nan), sigma.get(rcB, np.nan))
        if np.isfinite([t6, t4, dc[6.0], dc[4.0], sdc]).all():
            tol_t = max(2 * sigma[rcA], REL_TOL * t4)
            tol_dc = max(2 * sdc, DC_TOL_S)
            ok_t = abs(t4 - t6) <= tol_t
            ok_dc = abs(dc[4.0] - dc[6.0]) <= tol_dc
            print(f"VERDICT lap |T4-T6| {abs(t4-t6)*1e3:.0f} ms <= {tol_t*1e3:.0f} ms: "
                  f"{ok_t};  D-C |step| {abs(dc[4.0]-dc[6.0])*1e3:.0f} ms <= "
                  f"{tol_dc*1e3:.0f} ms: {ok_dc}  ->  "
                  f"{'CONVERGED at ds 4' if ok_t and ok_dc else 'NOT CONVERGED'}")

    make_figures(R, caps, sigma)


def make_figures(R, caps, sigma):
    meas_f = OUT / "measured.npz"
    if not meas_f.exists():
        print("no measured.npz (run mode writes it) -- figures skipped")
        return
    M = dict(np.load(meas_f))
    span = M["span"]
    rc0 = caps[0]
    colors = {10.0: "tab:orange", 6.0: "tab:green", 4.0: "tab:red"}
    ok = [ds for ds in DS_LIST if _ok(R[(ds, rc0, "base")])]
    if not ok:
        print("no ok base solves -- figures skipped")
        return
    fin = min(ok)
    rf = R[(fin, rc0, "base")]
    L = float(M["L"])

    # Figure A (validation): v(s) per ds vs measured; residual vs finest mesh
    figA, (axv, axr) = plt.subplots(2, 1, figsize=(13, 7), sharex=True,
                                    gridspec_kw={"height_ratios": [3, 1]})
    if np.isfinite(span).all():
        for ax in (axv, axr):
            ax.axvspan(span[0] / 1e3, span[1] / 1e3, color="0.88")
    axv.plot(M["s"] / 1e3, M["v_meas"] * 3.6, color="0.45", lw=1.4, label="measured")
    for ds in ok:
        d = R[(ds, rc0, "base")]
        axv.plot(d["s"] / 1e3, d["v"] * 3.6, color=colors[ds], lw=1.0,
                 label=f"collocation ds={ds:g} m ({d['lap']:.3f} s)")
        if ds != fin:
            vf = np.interp(d["s"], rf["s"], rf["v"], period=L)
            axr.plot(d["s"] / 1e3, (d["v"] - vf) * 3.6, color=colors[ds], lw=0.9,
                     label=f"ds {ds:g} - ds {fin:g}")
    axv.set_ylabel("speed [km/h]")
    axv.set_title(f"Mesh convergence: optimal v(s) per mesh vs measured "
                  f"(R_cap={rc0:g} MJ, {VERSION} Suzuka Q)")
    axv.legend(loc="lower right", fontsize=8); axv.grid(True, alpha=0.3)
    axr.axhline(0, color="0.5", lw=0.8)
    axr.set_ylabel("dv [km/h]"); axr.set_xlabel("arc length s [km]")
    axr.legend(loc="upper right", fontsize=8); axr.grid(True, alpha=0.3)
    figA.tight_layout()
    outA = HERE / "mesh_convergence_validation.png"
    figA.savefig(outA, dpi=130)

    # Figure B (engineering): lap time per cap and D-C sensitivity vs ds
    figB, (axt, axd) = plt.subplots(1, 2, figsize=(13, 5))
    mk = {caps[0]: "o", caps[-1]: "s"}
    for rc in caps:
        xs, tb_, tp_ = [], [], []
        for ds in DS_LIST:
            b, p = R[(ds, rc, "base")], R[(ds, rc, "pert")]
            if _ok(b):
                xs.append(ds); tb_.append(b["lap"])
                tp_.append(p["lap"] if _ok(p) else np.nan)
        if not xs:
            continue
        axt.plot(xs, tb_, marker=mk.get(rc, "o"), lw=1.2, label=f"R={rc:g} MJ base")
        axt.plot(xs, tp_, marker="x", ls="none", color="k", ms=7,
                 label="perturbed start" if rc == caps[0] else None)
    axt.invert_xaxis()
    axt.set_xlabel("mesh spacing ds [m] (finer ->)"); axt.set_ylabel("lap time [s]")
    axt.set_title("Lap time vs mesh (x = perturbed-start solve: noise floor)")
    axt.grid(True, alpha=0.3); axt.legend(fontsize=8)
    if len(caps) >= 2:
        rcA, rcB = caps[0], caps[1]
        sdc = np.hypot(sigma.get(rcA, np.nan), sigma.get(rcB, np.nan))
        xs, dcs = [], []
        for ds in DS_LIST:
            a, b = R[(ds, rcA, "base")], R[(ds, rcB, "base")]
            if _ok(a) and _ok(b):
                xs.append(ds); dcs.append(b["lap"] - a["lap"])
        if xs:
            axd.errorbar(xs, dcs, yerr=(2 * sdc if np.isfinite(sdc) else None),
                         marker="o", capsize=4, lw=1.2, color="tab:purple")
        axd.invert_xaxis()
        axd.set_xlabel("mesh spacing ds [m] (finer ->)")
        axd.set_ylabel(f"dT  {rcA:g} -> {rcB:g} MJ recharge cap [s]")
        axd.set_title("D-C sensitivity vs mesh (bars = +-2 sigma noise)")
        axd.grid(True, alpha=0.3)
    figB.tight_layout()
    outB = HERE / "mesh_convergence_engineering.png"
    figB.savefig(outB, dpi=130)
    print(f"wrote {outA.name} and {outB.name} into scripts/")


def main():
    global OUT, VERSION
    from stresstest.rulebook.loader import load_rulebook
    from plot_gate1_qss import RULE_VERSION
    from collocate_gate1 import energy_rules
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("run", "report"))
    ap.add_argument("--ds", type=float, nargs="+", default=list(DS_LIST),
                    help="mesh spacings to run (subset of DS_LIST)")
    ap.add_argument("--force", action="store_true", help="redo existing results")
    a = ap.parse_args()
    rules = energy_rules(load_rulebook(RULE_VERSION))
    VERSION = rules["version"]
    OUT = results_dir(VERSION)
    caps = rules["recharge_caps"]
    print(f"[{VERSION}] results folder: {OUT}  caps {caps} MJ")
    if a.mode == "run":
        bad = [d for d in a.ds if d not in DS_LIST]
        if bad:
            ap.error(f"--ds must be in {DS_LIST}, got {bad}")
        run(a.ds, caps, a.force)
    else:
        report(caps)


if __name__ == "__main__":
    main()