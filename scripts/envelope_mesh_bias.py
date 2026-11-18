"""D-A output A, T2: size the ds-6 mesh bias on the output A headline (R26 Suzuka Q).

Why. Output A ran at ds 6. The D-C investigation (mesh_convergence.py) found the ds-6
laps 50-110 ms faster than ds 4 at fixed eps (node-sampled curvature under-reads the
apexes) -- the same order as the envelope budget itself. Whether that bias moves the
headline (the spread of near-optimal peak speeds on the long straights, 4 MJ vs 8.5 MJ)
was not measured. This script re-solves the three long-straight windows of the headline
at ds 4 and compares.


  windows   W8, W10, W14 -- the headline windows (X2 set). A window is its apex
            interval (hazard.windows.window_nodes), so the ds-4 window is the SAME
            stretch of track as at ds 6: indices cannot shift.
  reference ds-4 best over every saved start at nominal eps (mesh_convergence.load_best:
            base / pert / cont, eps_final = 0.03 h = 0.12): the protocol as written,
            mesh and eps moving together as the protocol couples them.
  budget    dT held at the ds-6 COMMON value, 2 sigma_min = 24.9 ms (D-A decision 9),
            in seconds, for both caps -- only the mesh changes. DERIVED from the ds-6
            noise floor (noise_floor.lap_sigma); no sigma exists at ds 4 (the ds-4
            starts are not independent: cont reproduces base / pert to <= 1 ms, Q3).
  solves    tag b2, both caps, both sides: 12 solves, warm-started from the ds-4
            reference, termination collocation.ACCEPTABLE_TIGHT (the v15 policy).
  compared  the ds-6 headline exactly as envelope_run.common_dt_section computed it:
            spread S_c(W) = phi_max - phi_min at 8.5 MJ tag x2 and 4 MJ tag d2 (for
            the smallest-sigma cap x2 IS d2); ratio R(W) = S_4(W) / S_8.5(W).
STOP RULE (registered): no further mesh (no ds 3), whatever the result.

Correctness (PASS / FAIL), registered before the run:
  K1 window identity: window_nodes on the ds-6 mesh reproduces the stored ds-6 nodes
     of every window exactly; every ds-4 window node lies inside its apex interval and
     the first / last node is within one ds-4 spacing of the apexes
  K2 references: each ds-4 reference is on the ds-4 mesh, success, nominal eps
  K3 budget: every ds-6 headline file is present and dT equals its saved delta_t
     (to 1e-9 s)
  K4 every b2 solve converged (ok / acc), within budget (J_reg <= budget + 1e-5 s),
     at least as extreme as its reference (to within the LSE bias, 0.1 m/s)

A-priori (Rule 13), registered before the run (the ds-6 values are read from disk):
  M1 headline holds: R(W) > 1 at ds 4 in all three windows
  M2 8.5 MJ spread moves by <= 20 % (ds 6 -> ds 4) in each window
     (the 8.5 MJ long straights sit at the C5.2.8 taper ceiling, a regulatory limit
     the mesh cannot move; the max-side lift is small, G4: 1.6-4.9 km/h at 4 sigma)
  M3 4 MJ spread at ds 4 >= 0.9 x its ds-6 value in each window
     (the 4 MJ energy placement is flat in the optimum; eps falls 0.18 -> 0.12 at
     ds 4, so reshaping the lap costs less regularisation inside the same budget)
  M4 R(ds 4) / R(ds 6) within [0.8, 1.5] in each window
  Likeliest miss: W10 at 4 MJ (G3 chord test: a structure jump between 1 and 2 sigma;
  v15: the 4 MJ W10 peak moves with the eps choice).

Two modes:
  run    : solve every missing (window, cap, side); resumable, one .npz each in
           data/envelope/<VERSION>-<MODEL_FORM>/ds4_W{ww}_{side}_r{cap}_b2.npz
           (gitignored). A failed solve is recorded, not retried. K1 / K2 are judged
           here (they need the world) and saved into every result.
  report : judge K1-K4 and M1-M4, print the table, write Figure A (validation: v(s)
           through each window, ds 6 vs ds 4, reference and the max / min laps) and
           Figure B (engineering: spread per window and cap, ds 6 vs ds 4, with R)
           into scripts/. A gate blocks its verdicts, not the data (Debug #34).

Run (longest window first):
  .venv\\Scripts\\python -u scripts\\envelope_mesh_bias.py run > data\\envelope_mesh_bias_run.txt 2>&1
  .venv\\Scripts\\python scripts\\envelope_mesh_bias.py report > data\\envelope_mesh_bias_report.txt 2>&1
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import envelope_run as er  # noqa: E402
import mesh_convergence as mc  # noqa: E402
import noise_floor as nf  # noqa: E402

DS_FINE = 4.0                               # m; the check mesh
DS_BASE = er.DS                             # m; the output A mesh (6)
WINDOWS = (10, 14, 8)                       # headline windows, longest first
TAG = "b2"                                  # 2 sigma_min (ds 6), solved at ds 4
SIDES = er.SIDES
MS_TO_KMH = er.MS_TO_KMH
TOL_DT_S = 1e-9                             # K3
M2_REL = 0.20
M3_MIN_FRAC = 0.9
M4_BAND = (0.8, 1.5)
LIKELIEST_MISS = (10, 4.0)


def _fname(w, side, cap):
    return er.OUT / f"ds{DS_FINE:g}_W{w:02d}_{side}_r{cap:g}_{TAG}.npz"


def _load(w, side, cap):
    f = _fname(w, side, cap)
    if not f.exists():
        return None
    d = dict(np.load(f, allow_pickle=False))
    return {k: (v.item() if np.ndim(v) == 0 else v) for k, v in d.items()}


def common_dt(caps):
    """The headline budget: 2 x the smallest ds-6 noise-floor sigma over the caps,
    and the ds-6 tag that holds the headline at each cap (common_dt_section)."""
    sig = {c: nf.lap_sigma(c)[0] for c in caps}
    s_min = min(sig.values())
    tag_of = {c: ("d2" if np.isclose(sig[c], s_min) else "x2") for c in caps}
    return 2.0 * s_min, tag_of


def window_identity(win, s_base, s_fine, L):
    """K1 for one window: (identity on the ds-6 mesh, fine nodes inside and within one
    fine spacing of the apexes, fine node indices)."""
    from stresstest.hazard.windows import window_nodes
    idx6, _, _ = window_nodes(win.apex_in, win.apex_out, s_base, L)
    same = idx6.shape == np.shape(win.nodes) and bool(np.all(idx6 == win.nodes))
    idx4, wraps, _ = window_nodes(win.apex_in, win.apex_out, s_fine, L)
    h4 = float(s_fine[1] - s_fine[0])
    sn = s_fine[idx4]
    if wraps:
        inside = bool(np.all((sn >= win.apex_in) | (sn <= win.apex_out)))
    else:
        inside = bool(np.all((sn >= win.apex_in) & (sn <= win.apex_out)))
    d_in = np.mod(sn[0] - win.apex_in, L)
    d_out = np.mod(win.apex_out - sn[-1], L)
    near = bool(d_in < h4 + 1e-9 and d_out < h4 + 1e-9)
    return same, inside and near, idx4


def run(caps, force, verbose=False):
    from stresstest.physics import collocation as co
    from collocate_gate1 import collo_world
    from hazard_windows_suzuka import build_windows

    b = build_windows()
    wins = {w.index: w for w in b["wins"]}
    ctx = mc.setup()
    s4, kappa4, theta4, L = collo_world(ctx["world"], DS_FINE)
    if not np.isclose(L, b["L"]):
        raise ValueError("window lap length and solve lap length differ")
    k1 = {}
    for wi in sorted(wins):
        same, near, _ = window_identity(wins[wi], b["s_c"], s4, L)
        k1[wi] = same and near
    k1_all = all(k1.values())
    print(f"K1 window identity (all {len(wins)} windows on ds {DS_BASE:g}; ds-{DS_FINE:g} "
          f"nodes inside, within one spacing): {er.ok(k1_all)}"
          + ("" if k1_all else f"  failing: {[w for w, v in k1.items() if not v]}"),
          flush=True)
    d_t, tag_of = common_dt(caps)
    er.OUT.mkdir(parents=True, exist_ok=True)
    refs = {}
    for cap in caps:
        d, start = mc.load_best(mc.OUT, DS_FINE, cap)
        ref = er.result_from_npz(d)
        k2 = (ref.s.shape == s4.shape and bool(np.allclose(ref.s, s4))
              and ref.success and np.isclose(ref.eps_final,
                                             mc.EPS_COEF * float(d["h"]) / mc.POLISH_RATIO))
        refs[cap] = (ref, start, k2)
        print(f"--- {cap:g} MJ: ds-{DS_FINE:g} reference {ref.lap_time_s:.3f} s ({start}), "
              f"eps {ref.eps_final:.3f}, J*_reg {ref.j_reg:.6f} s; K2 {er.ok(k2)}",
              flush=True)
    print(f"budget dT = {d_t*1e3:.2f} ms for both caps (ds-6 common, decision 9)",
          flush=True)
    for wi in WINDOWS:
        win = wins[wi]
        _, _, idx4 = window_identity(win, b["s_c"], s4, L)
        for cap in caps:
            ref, start, k2 = refs[cap]
            if not k2:
                print(f"   W{wi} {cap:g} MJ: reference fails K2 -- not solved", flush=True)
                continue
            for side in SIDES:
                f = _fname(wi, side, cap)
                if f.exists() and not force:
                    continue
                spec = co.EnvelopeSpec(nodes=idx4, sense=side, j_budget=ref.j_reg + d_t,
                                       eps=ref.eps_final)
                meta = dict(window=wi, sense=side, recharge_cap=cap, tag=TAG,
                            ds=DS_FINE, delta_t=d_t, base_tag=tag_of[cap],
                            budget=spec.j_budget, ref_start=start,
                            ref_lap=ref.lap_time_s, ref_jreg=ref.j_reg,
                            ref_eps=ref.eps_final, nodes=idx4,
                            apex_in=win.apex_in, apex_out=win.apex_out,
                            k1=k1_all, k1_window=k1[wi], k2=k2,
                            model_form=co.MODEL_FORM)
                t0 = time.perf_counter()
                try:
                    r = co.solve_collocation(
                        s4, kappa4, theta4, ctx["m"], ctx["grip"].mu, ctx["grip"].q_l,
                        recharge_cap_mj=cap, v_warm=ref.v, pk_warm=ref.p_k,
                        soc_window_mj=ctx["soc"], ers_abs_cap_kw=ctx["ers"],
                        q_d=ctx["q_d"], polish=True, max_iter=mc.MAX_ITER,
                        verbose=verbose, envelope=spec, warm=ref,
                        ipopt_options=er.ACCEPTABLE, **ctx["tables"])
                except RuntimeError as e:          # recorded, not retried
                    wall = time.perf_counter() - t0
                    np.savez(f, failed=True, wall_s=wall, msg=str(e)[:500], **meta)
                    print(f"   W{wi} {side} {cap:g} MJ: FAILED after {wall/60:.1f} min",
                          flush=True)
                    continue
                wall = time.perf_counter() - t0
                np.savez(f, failed=False, wall_s=wall, s=r.s, v=r.v, E=r.E, t=r.t,
                         p_k=r.p_k, lap=r.lap_time_s, j_reg=r.j_reg,
                         eps_final=r.eps_final, iters=r.iters, success=r.success,
                         phi=r.phi_exact_ms, dual=r.budget_dual, status=r.return_status,
                         constr_viol=r.constr_viol, inf_du=r.inf_du,
                         term_policy="ACCEPTABLE_TIGHT", **meta)
                phi_ref = float(np.max(ref.v[idx4]))
                print(f"   W{wi} {side} {cap:g} MJ: phi {r.phi_exact_ms*MS_TO_KMH:.1f} "
                      f"km/h (ref {phi_ref*MS_TO_KMH:.1f}), slack "
                      f"{spec.j_budget - r.j_reg:+.1e} s, dual {r.budget_dual:.2f}, "
                      f"iters {r.iters}, {r.return_status} ({wall/60:.1f} min)",
                      flush=True)


def report(caps):
    print(f"=== output A mesh bias ({mc.VERSION}, T2, Suzuka Q): windows "
          f"{list(WINDOWS)}, ds {DS_BASE:g} -> {DS_FINE:g} m, tag {TAG} ===")
    d_t, tag_of = common_dt(caps)
    print(f"common dT = {d_t*1e3:.2f} ms; ds-{DS_BASE:g} headline tags {tag_of}")
    refs = {}
    for cap in caps:
        try:
            d4, st4 = mc.load_best(mc.OUT, DS_FINE, cap)
            d6, st6 = mc.load_best(mc.OUT, DS_BASE, cap)
        except FileNotFoundError as e:
            print(f"   {cap:g} MJ: {e}")
            return
        refs[cap] = {DS_FINE: (d4, st4), DS_BASE: (d6, st6)}
        print(f"--- {cap:g} MJ: reference ds {DS_BASE:g} {float(d6['lap']):.3f} s ({st6}, "
              f"eps {float(d6['eps_final']):.3f}); ds {DS_FINE:g} {float(d4['lap']):.3f} s "
              f"({st4}, eps {float(d4['eps_final']):.3f})")

    phi, ext, k1, k2, k3, k4 = {}, {}, True, True, True, True
    n_req = n_ok = 0
    print(f"   {'W':>3} {'cap':>4} {'side':>4} {'ds6 phi':>8} {'ds4 phi':>8} "
          f"{'ds4 ref':>8} {'slack s':>9} {'dual':>6} {'iters':>6} {'min':>5}  status")
    for wi in WINDOWS:
        for cap in caps:
            for side in SIDES:
                n_req += 1
                d6 = er._load(wi, side, cap, tag_of[cap])
                p6 = (float(d6["phi"]) * MS_TO_KMH
                      if d6 is not None and not d6["failed"] and d6["success"] else np.nan)
                if d6 is None or d6["failed"]:
                    k3 = False
                elif abs(float(d6["delta_t"]) - d_t) > TOL_DT_S:
                    k3 = False
                d = _load(wi, side, cap)
                if d is None or d["failed"] or not d["success"]:
                    k4 = False
                    why = ("not run" if d is None else
                           "FAILED" if d["failed"] else "NOT CONVERGED")
                    print(f"   W{wi:>2} {cap:4g} {side:>4} {p6:8.1f} {'--':>8} "
                          f"{'':>8} {'':>9} {'':>6} {'':>6} {'':>5}  {why}")
                    phi[(wi, cap, side)] = (p6, np.nan)
                    if d is not None:
                        k1 &= bool(d["k1"])
                        k2 &= bool(d["k2"])
                    continue
                k1 &= bool(d["k1"])
                k2 &= bool(d["k2"])
                k3 &= abs(float(d["delta_t"]) - d_t) <= TOL_DT_S
                v4ref = np.asarray(refs[cap][DS_FINE][0]["v"], float)
                phi_ref = float(np.max(v4ref[np.asarray(d["nodes"], int)]))
                slack = float(d["budget"]) - float(d["j_reg"])
                good = slack >= -er.TOL_BUDGET_S and (
                    float(d["phi"]) >= phi_ref - er.LSE_BIAS_MS if side == "max"
                    else float(d["phi"]) <= phi_ref + er.LSE_BIAS_MS)
                k4 &= good
                n_ok += 1
                p4 = float(d["phi"]) * MS_TO_KMH
                phi[(wi, cap, side)] = (p6, p4)
                print(f"   W{wi:>2} {cap:4g} {side:>4} {p6:8.1f} {p4:8.1f} "
                      f"{phi_ref*MS_TO_KMH:8.1f} {slack:+9.1e} {float(d['dual']):6.2f} "
                      f"{int(d['iters']):6d} {float(d['wall_s'])/60:5.1f}  "
                      f"{er.STATUS_SHORT.get(str(d.get('status', '')), 'ok')}"
                      + ("" if good else "  <- budget / extremeness"))
    print(f"K1 window identity (saved at run time): {er.ok(k1)}")
    print(f"K2 ds-{DS_FINE:g} references on mesh, success, nominal eps: {er.ok(k2)}")
    print(f"K3 every ds-{DS_BASE:g} headline file present and dT = its delta_t (to "
          f"{TOL_DT_S:g} s): {er.ok(k3)}")
    print(f"K4 {n_ok}/{n_req} b2 solves converged, within budget, at least as extreme "
          f"as the reference: {er.ok(k4 and n_ok == n_req)}")
    gate = k1 and k2 and k3 and k4 and n_ok == n_req
    sp = {}
    for wi in WINDOWS:
        for cap in caps:
            mx, mn = phi.get((wi, cap, "max")), phi.get((wi, cap, "min"))
            for j, ds in enumerate((DS_BASE, DS_FINE)):
                sp[(wi, cap, ds)] = (mx[j] - mn[j]) if mx and mn else np.nan
    print("--- spread phi_max - phi_min [km/h] at the common dT; R = S_4 / S_8.5 ---")
    print(f"   W   8.5 MJ ds6 / ds4 (chg)     4 MJ ds6 / ds4 (chg)     R ds6 / ds4 (x)")
    rr = {}
    for wi in WINDOWS:
        a6, a4 = sp[(wi, 8.5, DS_BASE)], sp[(wi, 8.5, DS_FINE)]
        b6, b4 = sp[(wi, 4.0, DS_BASE)], sp[(wi, 4.0, DS_FINE)]
        r6, r4 = b6 / a6, b4 / a4
        rr[wi] = (r6, r4)
        print(f"  {wi:2d}   {a6:5.1f} / {a4:5.1f} ({a4/a6-1:+5.0%})     "
              f"{b6:5.1f} / {b4:5.1f} ({b4/b6-1:+5.0%})     "
              f"{r6:4.2f} / {r4:4.2f} (x{r4/r6:.2f})")
    if not gate:
        print("GATE: correctness incomplete -- M1-M4 NOT judged; table above is PARTIAL")
    else:
        m1 = all(rr[w][1] > 1.0 for w in WINDOWS)
        print(f"M1 headline holds, R > 1 at ds {DS_FINE:g} in {list(WINDOWS)}: {er.pred(m1)}")
        off2 = [w for w in WINDOWS
                if abs(sp[(w, 8.5, DS_FINE)] / sp[(w, 8.5, DS_BASE)] - 1.0) > M2_REL]
        print(f"M2 8.5 MJ spread within +-{M2_REL:.0%}; outside: {off2}: {er.pred(not off2)}")
        off3 = [w for w in WINDOWS
                if not sp[(w, 4.0, DS_FINE)] >= M3_MIN_FRAC * sp[(w, 4.0, DS_BASE)]]
        print(f"M3 4 MJ spread >= {M3_MIN_FRAC:g} x ds 6; below: {off3}: {er.pred(not off3)}")
        lo, hi = M4_BAND
        off4 = [w for w in WINDOWS if not lo <= rr[w][1] / rr[w][0] <= hi]
        print(f"M4 R(ds 4) / R(ds 6) in [{lo:g}, {hi:g}]; outside: {off4}: "
              f"{er.pred(not off4)}")
        print(f"(likeliest miss registered: W{LIKELIEST_MISS[0]} at "
              f"{LIKELIEST_MISS[1]:g} MJ)")
    make_figures(caps, refs, tag_of, sp, rr)


def make_figures(caps, refs, tag_of, sp, rr):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    col = {DS_BASE: "tab:blue", DS_FINE: "tab:red"}
    figA, axs = plt.subplots(len(caps), len(WINDOWS), figsize=(4.6 * len(WINDOWS),
                                                             3.4 * len(caps)),
                             squeeze=False)
    for i, cap in enumerate(caps):
        for j, wi in enumerate(WINDOWS):
            ax = axs[i][j]
            lo_s = hi_s = None
            for ds in (DS_BASE, DS_FINE):
                d_ref = refs[cap][ds][0]
                laps = {sd: (er._load(wi, sd, cap, tag_of[cap]) if ds == DS_BASE
                             else _load(wi, sd, cap)) for sd in SIDES}
                any_lap = next((z for z in laps.values() if z is not None), None)
                if any_lap is None:
                    continue
                nodes = np.asarray(any_lap["nodes"], int)
                s_r = np.asarray(d_ref["s"], float)
                L = float(s_r[-1])
                pad = 150.0
                a, b = float(s_r[nodes[0]]) - pad, float(s_r[nodes[-1]]) + pad
                wrap = b < a + pad
                x = np.mod(s_r - a, L) + a if wrap else s_r
                order = np.argsort(x)
                ax.plot(x[order], np.asarray(d_ref["v"])[order] * MS_TO_KMH,
                        color=col[ds], lw=0.9, ls=":", label=f"ds {ds:g} reference")
                for sd, ls in (("max", "-"), ("min", "--")):
                    z = laps[sd]
                    if z is None or z["failed"] or not z["success"]:
                        continue
                    xs = np.mod(np.asarray(z["s"]) - a, L) + a if wrap else np.asarray(z["s"])
                    o = np.argsort(xs)
                    ax.plot(xs[o], np.asarray(z["v"])[o] * MS_TO_KMH, color=col[ds],
                            lw=1.1, ls=ls, label=f"ds {ds:g} {sd}")
                lo_s = a if lo_s is None else min(lo_s, a)
                hi_s = (a + np.mod(b - a, L)) if hi_s is None else max(hi_s, a + np.mod(b - a, L))
            if lo_s is not None:
                ax.set_xlim(lo_s, hi_s)
            ax.set_title(f"W{wi}, {cap:g} MJ", fontsize=9)
            ax.set_xlabel("s [m] (unwrapped across s = 0)", fontsize=8)
            ax.set_ylabel("v [km/h]", fontsize=8)
            ax.grid(alpha=0.3)
            if i == 0 and j == 0:
                ax.legend(fontsize=7, loc="lower center")
    figA.suptitle(f"Mesh bias (validation): reference and 2$\\sigma_{{min}}$ envelope "
                  f"laps, ds {DS_BASE:g} vs ds {DS_FINE:g} ({mc.VERSION}, T2)")
    figA.tight_layout()
    fa = HERE / "envelope_mesh_bias_validation.png"
    figA.savefig(fa, dpi=130)
    plt.close(figA)

    figB, ax = plt.subplots(figsize=(10, 4.4))
    x = np.arange(len(WINDOWS))
    bars = [(8.5, DS_BASE), (8.5, DS_FINE), (4.0, DS_BASE), (4.0, DS_FINE)]
    wdt = 0.8 / len(bars)
    hatch = {DS_BASE: "", DS_FINE: "//"}
    ccol = {8.5: "tab:blue", 4.0: "tab:orange"}
    for k, (cap, ds) in enumerate(bars):
        ax.bar(x + (k - 1.5) * wdt, [sp[(w, cap, ds)] for w in WINDOWS], wdt,
               color=ccol[cap], hatch=hatch[ds], edgecolor="k", lw=0.5,
               label=f"{cap:g} MJ, ds {ds:g}")
    top = np.nanmax([sp[k] for k in sp]) if np.isfinite(list(sp.values())).any() else 1.0
    for j, wi in enumerate(WINDOWS):
        r6, r4 = rr[wi]
        ax.text(x[j], 1.04 * top, f"R {r6:.2f} -> {r4:.2f}", ha="center", fontsize=8)
    ax.set_ylim(0, 1.15 * top)
    ax.set_xticks(x)
    ax.set_xticklabels([f"W{w}" for w in WINDOWS])
    ax.set_ylabel(r"$\varphi_{max} - \varphi_{min}$ [km/h]")
    ax.set_title(f"Output A headline vs mesh ({mc.VERSION}, T2, Suzuka Q, common "
                 f"$\\delta T$): R = 4 MJ / 8.5 MJ spread")
    ax.grid(alpha=0.3, axis="y")
    ax.legend(fontsize=8, ncol=2, loc="lower right")
    figB.tight_layout()
    fb = HERE / "envelope_mesh_bias_engineering.png"
    figB.savefig(fb, dpi=130)
    plt.close(figB)
    print(f"figures: {fa.name}, {fb.name} in scripts/")


def main():
    from stresstest.physics.collocation import MODEL_FORM
    from stresstest.rulebook.loader import load_rulebook
    from plot_gate1_qss import RULE_VERSION
    from collocate_gate1 import energy_rules
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("run", "report"))
    ap.add_argument("--force", action="store_true", help="redo existing results")
    ap.add_argument("--verbose", action="store_true", help="full IPOPT log")
    a = ap.parse_args()
    rules = energy_rules(load_rulebook(RULE_VERSION))
    mc.VERSION = rules["version"]
    mc.OUT = mc.results_dir(mc.VERSION)
    er.OUT = er.OUT_ROOT / f"{mc.VERSION}-{MODEL_FORM}"
    caps = tuple(rules["recharge_caps"])
    if sorted(caps) != [4.0, 8.5]:
        ap.error(f"the registered checks are for caps 4 and 8.5 MJ, got {caps}")
    print(f"[{mc.VERSION}] laps: {mc.OUT}\n        envelope: {er.OUT}  caps {caps} MJ")
    if a.mode == "run":
        run(caps, a.force, a.verbose)
    else:
        report(caps)


if __name__ == "__main__":
    main()