"""D-A output A, T2: size the ds-6 mesh bias on the output A headline (R26 Suzuka Q).

Why. Output A ran at ds 6. The D-C investigation (mesh_convergence.py) found the ds-6
laps 50-110 ms faster than ds 4 at fixed eps (node-sampled curvature under-reads the
apexes) -- the same order as the envelope budget itself. Whether that bias moves the
headline (the spread of near-optimal peak speeds on the long straights, 4 MJ vs 8.5 MJ)
was not measured. This script re-solves the three long-straight windows of the headline
at ds 4 and compares.

Design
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

A-priori, registered before the run (the ds-6 values are read from disk):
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

RESULT: K1-K4 PASS, M1-M4 PASS; likeliest miss wrong (W10 4 MJ moved
+5 %). R ds 6 -> 4: W10 2.64 -> 2.56, W14 2.41 -> 3.43, W8 1.80 -> 1.73. Max sides move
<= 0.9 km/h; min sides 0.5-1.7 km/h deeper, except W14 4 MJ min 297.2 -> 287.2 km/h,
which carries the whole W14 change.

DIAGNOSTIC (decision 19a): is the W14 4 MJ min change the mesh / eps, or was the ds-6
d2 min a local optimum (output A is an inner bound)? One ds-6 solve with everything as
the ds-6 d2 solve (reference, eps 0.18, budget J*_reg + 24.9 ms, window nodes, policy)
EXCEPT the warm start: the ds-4 b2 min lap, interpolated onto the ds-6 mesh by
mesh_convergence.cont_warm (every state and control). The first b2 run did not save
f_x / p_km / f_xm, so the ds-4 solve is first repeated with every field saved into a
separate file (*_full; the original record stands); IPOPT is deterministic on one
machine, so that repeat is itself a check. The kernel's eps guard (Debug #8) compares
the budget's eps with the reference's: the budget here is the ds-6 reference's, so the
warm namespace carries the ds-6 reference eps -- the ds-4 lap is a starting point only.
Registered before the run:
  D0 (correctness) the ds-4 repeat converges and reproduces phi to <= 0.05 km/h
  D1 (correctness) the diagnostic converges (ok / acc), within budget, on the ds-6 W14
     nodes, eps = the ds-6 reference eps, budget = the d2 file's budget to 1e-9 s
  D2 (prediction) phi_dg >= 297.2 - 2.0 = 295.2 km/h -- explanation 1 (mesh / eps);
     basis: at the ds-4 dual (57 (m/s)/s) a further 2.8 m/s needs ~49 ms more budget,
     about the whole 4-sigma budget, so the 287 km/h lap should not fit in 24.9 ms at
     ds 6 -- but a dual is local and cannot exclude a separate basin.
  Verdict rule (registered): phi_dg >= 295.2 -> mesh / eps (the ds-6 d2 min stands);
  phi_dg <= 289.2 -> the ds-6 d2 min was a local optimum (loose inner bound); between
  -> both contribute, split reported. Any phi_dg below the d2 value is a legal ds-6 lap
  in the same budget, so the more extreme of the two is the ds-6 2-sigma min (the
  option-b logic of decision 10), and the ds-6 W14 4 MJ spread / R are restated.
RESULT: D0 PASS (287.190 reproduced exactly, 1443 iters); D1 PASS;
D2 PREDICTION MISSED -- phi_dg 289.68 km/h (d2 297.18; ds-4 b2 287.19). VERDICT: BOTH
contribute -- of the 10.0 km/h ds 6 -> 4 change, 7.5 is a ds-6 local optimum (the d2
min was a loose inner bound) and 2.5 is mesh / eps. The diagnostic lands in a
different basin: dual 28.55 vs d2 86.06, so the dual argument behind D2 (a slope of
the d2 basin) could not see it. Restated ds-6 2-sigma (option-b logic): W14 4 MJ min
289.68, spread 18.5 -> 26.0 km/h, R 2.41 -> 3.38 -- against ds-4 3.43 (x1.01). With
the local optimum removed, all three headline ratios move <= 4 % with the mesh
(x0.97, x1.01, x0.96). The 4-sigma W14 4 MJ min (d4, 285.53) is more extreme than the
restated 2-sigma, so the 4-sigma table stands.

MULTI-START (decision 20a): is W14 4 MJ min the only loose 2-sigma bound in the
headline? The other 11 headline solves (W8, W10, W14 x both caps x both sides, at ds 6
and the common dT) are re-solved once more, each warm-started from its own d4 (4-sigma)
lap -- legal-shaped, structurally different from the reference, every field on disk.
Everything else is the published solve: nodes, budget (J*_reg + 24.9 ms), eps 0.18,
termination policy. The 2-sigma value is the most extreme legal lap at that budget
(option-b logic, decision 10) over: the published tag (8.5 MJ x2, 4 MJ d2), the 4 MJ c2
(same budget, as 4 MJ own sigma = the common sigma; exists in W8 only), the decision-19a
diagnostic (W14 4 MJ min) and this start. STOP RULE: no third start, whatever the result.
Correctness (PASS / FAIL), registered before the run:
  Q1 every d4 warm lap present and converged; every ms solve converged (ok / acc) and
     within budget (J_reg <= budget + 1e-5 s)
  Q2 every ms solve on the published nodes, budget (to 1e-9 s) and eps
A-priori (Rule 13), registered before the run; "gain" = how much more extreme the ms
lap is than the published value (km/h, >= 0 when better, the side's direction):
  P1 max sides (6): gain <= 0.5 km/h each
     (ds-4 max sides matched ds 6 to <= 0.9 km/h; 8.5 MJ max sits at the C5.2.8 taper)
  P2 8.5 MJ min sides (W8, W10, W14): gain <= 1.0 km/h each
  P3 4 MJ min sides (W8, W10): gain <= 2.0 km/h each
     (P2 / P3: the ds-4 min sides, at a lower eps, were only 0.5-1.7 km/h deeper)
  P4 restated R within +-10 % of the published R in W8 and W10; W14 restated R >= 3.2
     (19a restated 3.38; the 8.5 MJ W14 sides should barely move)
  Decision trigger (registered): a gain > 2 km/h anywhere -> the 15-window multi-start
  (decision 20b) is recommended next; otherwise output A's 2-sigma headline closes.

Modes:
  run    : solve every missing (window, cap, side); resumable, one .npz each in
           data/envelope/<VERSION>-<MODEL_FORM>/ds4_W{ww}_{side}_r{cap}_b2.npz
           (gitignored). A failed solve is recorded, not retried. K1 / K2 are judged
           here (they need the world) and saved into every result.
  diag   : the decision-19a diagnostic (two solves: the ds-4 repeat, then ds 6),
           resumable, then its section of the report
  ms     : the decision-20a multi-start (11 ds-6 solves), resumable, then its section
  report : judge K1-K4 and M1-M4, print the table, write Figure A (validation: v(s)
           through each window, ds 6 vs ds 4, reference and the max / min laps) and
           Figure B (engineering: spread per window and cap, ds 6 vs ds 4, with R)
           into scripts/. A gate blocks its verdicts, not the data (Debug #34).

Run (longest window first):
  .venv\\Scripts\\python -u scripts\\envelope_mesh_bias.py run > data\\envelope_mesh_bias_run.txt 2>&1
  .venv\\Scripts\\python scripts\\envelope_mesh_bias.py report > data\\envelope_mesh_bias_report.txt 2>&1
Run (multi-start):
  .venv\\Scripts\\python -u scripts\\envelope_mesh_bias.py ms > data\\envelope_multistart.txt 2>&1
Run (diagnostic):
  .venv\\Scripts\\python -u scripts\\envelope_mesh_bias.py diag > data\\envelope_mesh_bias_diag.txt 2>&1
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
DIAG = (14, 4.0, "min")                     # decision 19a
D0_TOL_KMH = 0.05
MS_TAG = "ms"
P1_MAX_GAIN, P2_MAX_GAIN, P3_MAX_GAIN, P4_REL, P4_W14_MIN = 0.5, 1.0, 2.0, 0.10, 3.2
TRIGGER_GAIN = 2.0
D2_BAND_KMH = 2.0                           # either side of the d2 / b2 values


def _fname(w, side, cap):
    return er.OUT / f"ds{DS_FINE:g}_W{w:02d}_{side}_r{cap:g}_{TAG}.npz"


def _load(w, side, cap):
    return _npz(_fname(w, side, cap))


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


def _solve(ctx, s, kappa, theta, cap, spec, warm, verbose):
    from stresstest.physics import collocation as co
    return co.solve_collocation(
        s, kappa, theta, ctx["m"], ctx["grip"].mu, ctx["grip"].q_l,
        recharge_cap_mj=cap, v_warm=warm.v, pk_warm=warm.p_k,
        soc_window_mj=ctx["soc"], ers_abs_cap_kw=ctx["ers"], q_d=ctx["q_d"],
        polish=True, max_iter=mc.MAX_ITER, verbose=verbose, envelope=spec, warm=warm,
        ipopt_options=er.ACCEPTABLE, **ctx["tables"])


def _solve_save(f, ctx, s, kappa, theta, cap, spec, warm, meta, verbose, label):
    """One envelope solve; every field the kernel's warm path and result_from_npz read
    is saved (the first b2 run saved too few for a warm start -- fixed here). A failed
    solve is recorded, not retried. Returns the saved dict or None. The setup stamp
    (physics.setup_stamp) is added to meta here, for every save."""
    meta = dict(meta, **ctx["stamp"])
    t0 = time.perf_counter()
    try:
        r = _solve(ctx, s, kappa, theta, cap, spec, warm, verbose)
    except RuntimeError as e:
        wall = time.perf_counter() - t0
        np.savez(f, failed=True, wall_s=wall, msg=str(e)[:500], **meta)
        print(f"   {label}: FAILED after {wall/60:.1f} min", flush=True)
        return None
    wall = time.perf_counter() - t0
    mc.check_grid(r.v, ctx, label)                              # decision 36 (c)
    out = dict(failed=False, wall_s=wall, s=r.s, v=r.v, E=r.E, t=r.t, p_k=r.p_k,
               p_ice=r.p_ice, f_x=r.f_x, p_km=r.p_km, f_xm=r.f_xm, lap=r.lap_time_s,
               j_reg=r.j_reg, reg_penalty=r.reg_penalty, eps_final=r.eps_final,
               iters=r.iters, success=r.success, phi=r.phi_exact_ms,
               dual=r.budget_dual, deploy=r.deploy_mj, harvest=r.harvest_mj,
               shadow=r.recharge_shadow_s_per_mj, status=r.return_status,
               constr_viol=r.constr_viol, inf_du=r.inf_du,
               term_policy="ACCEPTABLE_TIGHT")
    np.savez(f, **out, **meta)
    phi_ref = float(np.max(warm.v[spec.nodes])) if len(warm.v) == len(s) else np.nan
    print(f"   {label}: phi {r.phi_exact_ms*MS_TO_KMH:.1f} km/h (warm "
          f"{phi_ref*MS_TO_KMH:.1f}), slack {spec.j_budget - r.j_reg:+.1e} s, dual "
          f"{r.budget_dual:.2f}, iters {r.iters}, {r.return_status} ({wall/60:.1f} min)",
          flush=True)
    return out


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
                if mc.stamped_exists(f) and not force:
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
                _solve_save(f, ctx, s4, kappa4, theta4, cap, spec, ref, meta, verbose,
                            f"W{wi} {side} {cap:g} MJ")


def _fname_full():
    w, cap, side = DIAG
    return er.OUT / f"ds{DS_FINE:g}_W{w:02d}_{side}_r{cap:g}_{TAG}_full.npz"


def _fname_dg():
    w, cap, side = DIAG
    return er.OUT / f"ds{DS_BASE:g}_W{w:02d}_{side}_r{cap:g}_dg.npz"


def _npz(f):
    """A saved lap as a dict, or None if absent; a lap without the current setup
    stamp raises (physics.setup_stamp)."""
    if not f.exists():
        return None
    from stresstest.physics.setup_stamp import check_stamp
    d = dict(np.load(f, allow_pickle=False))
    check_stamp(d, f.name)
    return {k: (v.item() if np.ndim(v) == 0 else v) for k, v in d.items()}


def diag(caps, force, verbose=False):
    """Decision 19a: the ds-4 repeat with every field, then the ds-6 solve warm-started
    from it. Everything but the warm start is the ds-6 d2 solve."""
    from stresstest.physics import collocation as co
    from collocate_gate1 import collo_world
    from hazard_windows_suzuka import build_windows
    from stresstest.hazard.windows import window_nodes

    wi, cap, side = DIAG
    b = build_windows()
    win = {w.index: w for w in b["wins"]}[wi]
    ctx = mc.setup()
    s4, kappa4, theta4, L = collo_world(ctx["world"], DS_FINE)
    s6, kappa6, theta6, L6 = collo_world(ctx["world"], DS_BASE)
    if not (np.isclose(L, L6) and np.allclose(s6, b["s_c"])):
        raise ValueError("ds-6 solve mesh and window mesh differ")
    idx4, _, _ = window_nodes(win.apex_in, win.apex_out, s4, L)
    d_t, _ = common_dt(caps)
    orig = _load(wi, side, cap)
    if orig is None or orig["failed"] or not orig["success"]:
        print("the original b2 solve is missing or failed -- run 'run' first")
        return
    # step 1: the ds-4 repeat, every field saved (original record untouched)
    f1 = _fname_full()
    if not mc.stamped_exists(f1) or force:
        d, start = mc.load_best(mc.OUT, DS_FINE, cap)
        ref4 = er.result_from_npz(d)
        spec4 = co.EnvelopeSpec(nodes=idx4, sense=side, j_budget=ref4.j_reg + d_t,
                                eps=ref4.eps_final)
        if not (np.array_equal(idx4, np.asarray(orig["nodes"], int))
                and abs(spec4.j_budget - float(orig["budget"])) <= TOL_DT_S):
            raise ValueError("ds-4 repeat would not be the original solve (nodes / budget)")
        meta = dict(window=wi, sense=side, recharge_cap=cap, tag=TAG + "_full",
                    ds=DS_FINE, delta_t=d_t, budget=spec4.j_budget, ref_start=start,
                    ref_eps=ref4.eps_final, nodes=idx4, phi_orig=float(orig["phi"]),
                    model_form=co.MODEL_FORM)
        print(f"--- step 1: ds-{DS_FINE:g} repeat of W{wi} {cap:g} MJ {side} (original phi "
              f"{float(orig['phi'])*MS_TO_KMH:.2f} km/h)", flush=True)
        _solve_save(f1, ctx, s4, kappa4, theta4, cap, spec4, ref4, meta, verbose,
                    f"ds{DS_FINE:g} W{wi} {side} {cap:g} MJ repeat")
    src = _npz(f1)
    if src is None or src["failed"] or not src["success"]:
        print("step 1 failed -- the diagnostic is not run")
        diag_section(caps)
        return
    # step 2: ds 6, everything as d2 but the warm start
    f2 = _fname_dg()
    if not mc.stamped_exists(f2) or force:
        ref6, start6 = er.reference(cap)
        d2 = er._load(wi, side, cap, "d2")
        spec6 = co.EnvelopeSpec(nodes=np.asarray(win.nodes, int), sense=side,
                                j_budget=ref6.j_reg + d_t, eps=ref6.eps_final)
        warm = mc.cont_warm(src, s6)
        warm.eps_final = ref6.eps_final       # the budget's eps (module docstring)
        meta = dict(window=wi, sense=side, recharge_cap=cap, tag="dg", ds=DS_BASE,
                    delta_t=d_t, budget=spec6.j_budget, ref_start=start6,
                    ref_eps=ref6.eps_final, ref_lap=ref6.lap_time_s,
                    ref_jreg=ref6.j_reg, nodes=np.asarray(win.nodes, int),
                    warm_src=str(f1.name), d2_budget=float(d2["budget"]),
                    d2_nodes_same=bool(np.array_equal(np.asarray(d2["nodes"], int),
                                                      np.asarray(win.nodes, int))),
                    model_form=co.MODEL_FORM)
        print(f"--- step 2: ds-{DS_BASE:g} W{wi} {cap:g} MJ {side}, warm from the ds-"
              f"{DS_FINE:g} lap (d2 phi {float(d2['phi'])*MS_TO_KMH:.2f} km/h)", flush=True)
        _solve_save(f2, ctx, s6, kappa6, theta6, cap, spec6, warm, meta, verbose,
                    f"ds{DS_BASE:g} W{wi} {side} {cap:g} MJ diagnostic")
    diag_section(caps)


def diag_section(caps):
    wi, cap, side = DIAG
    src, dg = _npz(_fname_full()), _npz(_fname_dg())
    d2, d4 = er._load(wi, side, cap, "d2"), er._load(wi, side, cap, "d4")
    if src is None and dg is None:
        return
    print(f"--- diagnostic (decision 19a): W{wi} {cap:g} MJ {side} ---")
    d0 = (src is not None and not src["failed"] and bool(src["success"])
          and abs(float(src["phi"]) - float(src["phi_orig"])) * MS_TO_KMH <= D0_TOL_KMH)
    if src is not None and not src["failed"]:
        print(f"   ds-{DS_FINE:g} repeat: phi {float(src['phi'])*MS_TO_KMH:.3f} vs original "
              f"{float(src['phi_orig'])*MS_TO_KMH:.3f} km/h, iters {int(src['iters'])}")
    print(f"D0 ds-{DS_FINE:g} repeat converged and reproduces phi to <= {D0_TOL_KMH:g} km/h: "
          f"{er.ok(d0)}")
    if dg is None or dg["failed"] or not dg["success"] or d2 is None:
        print("D1 diagnostic converged, within budget, ds-6 nodes / eps / budget: FAIL "
              f"({'not run' if dg is None else 'failed' if dg['failed'] else 'not converged'})")
        return
    slack = float(dg["budget"]) - float(dg["j_reg"])
    d1 = (slack >= -er.TOL_BUDGET_S and bool(dg["d2_nodes_same"])
          and np.isclose(float(dg["eps_final"]), float(dg["ref_eps"]))
          and abs(float(dg["budget"]) - float(d2["budget"])) <= TOL_DT_S)
    p_dg, p_d2 = float(dg["phi"]) * MS_TO_KMH, float(d2["phi"]) * MS_TO_KMH
    p_b2 = float(_load(wi, side, cap)["phi"]) * MS_TO_KMH
    print(f"   ds-{DS_BASE:g} diagnostic: phi {p_dg:.2f} km/h (d2 {p_d2:.2f}, ds-{DS_FINE:g} "
          f"b2 {p_b2:.2f}), slack {slack:+.1e} s, dual {float(dg['dual']):.2f} (d2 dual "
          f"{float(d2['dual']):.2f}), iters {int(dg['iters'])}, {dg['status']}")
    if d4 is not None and not d4["failed"]:
        print(f"   context: ds-{DS_BASE:g} d4 (4 sigma) phi {float(d4['phi'])*MS_TO_KMH:.2f} km/h")
    print(f"D1 diagnostic converged, within budget, ds-6 nodes / eps / budget: {er.ok(d1)}")
    if not (d0 and d1):
        print("GATE: correctness incomplete -- D2 and the verdict NOT judged")
        return
    print(f"D2 phi_dg >= {p_d2:.1f} - {D2_BAND_KMH:g} = {p_d2 - D2_BAND_KMH:.1f} km/h "
          f"(mesh / eps): {er.pred(p_dg >= p_d2 - D2_BAND_KMH)}")
    if p_dg >= p_d2 - D2_BAND_KMH:
        v = "MESH / EPS -- the ds-6 d2 min stands"
    elif p_dg <= p_b2 + D2_BAND_KMH:
        v = "LOCAL OPTIMUM -- the ds-6 d2 min was a loose inner bound"
    else:
        v = "BOTH contribute"
    print(f"VERDICT (registered rule): {v}")
    if p_dg < p_d2:
        mx = er._load(wi, "max", cap, "d2")
        p_mx = float(mx["phi"]) * MS_TO_KMH
        x2 = er._load(wi, "max", 8.5, "x2"), er._load(wi, "min", 8.5, "x2")
        s85 = (float(x2[0]["phi"]) - float(x2[1]["phi"])) * MS_TO_KMH
        print(f"   restated ds-{DS_BASE:g} 2-sigma min {p_dg:.2f} km/h (more extreme than d2 "
              f"by {p_d2 - p_dg:.2f}): W{wi} {cap:g} MJ spread {p_mx - p_d2:.1f} -> "
              f"{p_mx - p_dg:.1f} km/h, R {(p_mx - p_d2)/s85:.2f} -> {(p_mx - p_dg)/s85:.2f}")


def _fname_ms(w, side, cap):
    return er.OUT / f"ds{DS_BASE:g}_W{w:02d}_{side}_r{cap:g}_{MS_TAG}.npz"


def ms_jobs(caps):
    """The 11 multi-start solves: every headline (window, cap, side) but the one the
    19a diagnostic already gave a second start."""
    return [(w, c, sd) for w in WINDOWS for c in caps for sd in SIDES
            if (w, c, sd) != DIAG]


def run_ms(caps, force, verbose=False):
    from stresstest.physics import collocation as co
    from collocate_gate1 import collo_world

    _, tag_of = common_dt(caps)
    ctx = mc.setup()
    s6, kappa6, theta6, _ = collo_world(ctx["world"], DS_BASE)
    refs = {c: er.reference(c) for c in caps}
    for w, cap, side in ms_jobs(caps):
        f = _fname_ms(w, side, cap)
        if mc.stamped_exists(f) and not force:
            continue
        label = f"W{w} {side} {cap:g} MJ ms"
        base = er._load(w, side, cap, tag_of[cap])
        d4 = er._load(w, side, cap, "d4")
        if base is None or base["failed"] or d4 is None or d4["failed"] or not d4["success"]:
            print(f"   {label}: published 2-sigma or d4 lap missing / failed -- skipped",
                  flush=True)
            continue
        ref, start = refs[cap]
        if not np.allclose(ref.s, s6):
            raise ValueError("ds-6 reference is not on the solve mesh")
        warm = er.result_from_npz(d4)
        nodes = np.asarray(base["nodes"], int)
        spec = co.EnvelopeSpec(nodes=nodes, sense=side, j_budget=float(base["budget"]),
                               eps=ref.eps_final)
        meta = dict(window=w, sense=side, recharge_cap=cap, tag=MS_TAG, ds=DS_BASE,
                    base_tag=tag_of[cap], budget=spec.j_budget,
                    base_budget=float(base["budget"]), base_phi=float(base["phi"]),
                    delta_t=float(base["delta_t"]), ref_start=start,
                    ref_eps=ref.eps_final, ref_jreg=ref.j_reg, nodes=nodes,
                    warm_tag="d4", warm_phi=float(d4["phi"]),
                    warm_eps=float(d4["eps_final"]), model_form=co.MODEL_FORM)
        _solve_save(f, ctx, s6, kappa6, theta6, cap, spec, warm, meta, verbose, label)
    ms_section(caps)


def _phi_kmh(d):
    if d is None or d["failed"] or not d["success"]:
        return np.nan
    return float(d["phi"]) * MS_TO_KMH


def ms_section(caps):
    if not any(_fname_ms(w, sd, c).exists() for w, c, sd in ms_jobs(caps)):
        return
    _, tag_of = common_dt(caps)
    print("--- multi-start (decision 20a): ds 6, common dT, warm from each solve's d4 lap ---")
    print(f"   {'W':>3} {'cap':>4} {'side':>4} {'publ.':>7} {'ms':>7} {'gain':>6} "
          f"{'c2':>7} {'dg':>7} {'2s val':>7} {'from':>5} {'dual':>6} {'iters':>6} "
          f"{'min':>5}")
    q1 = q2 = True
    gain, val, src = {}, {}, {}
    for w in WINDOWS:
        for cap in caps:
            for side in SIDES:
                sgn = 1.0 if side == "max" else -1.0
                base = er._load(w, side, cap, tag_of[cap])
                cands = {"publ": _phi_kmh(base)}
                if np.isclose(cap, min(caps, key=lambda c: nf.lap_sigma(c)[0])):
                    cands["c2"] = _phi_kmh(er._load(w, side, cap, "c2"))
                if (w, cap, side) == DIAG:
                    cands["dg"] = _phi_kmh(_npz(_fname_dg()))
                    ms = None
                else:
                    ms = _npz(_fname_ms(w, side, cap))
                    if ms is None or ms["failed"] or not ms["success"]:
                        q1 = False
                    else:
                        q1 &= float(ms["budget"]) - float(ms["j_reg"]) >= -er.TOL_BUDGET_S
                        q2 &= (base is not None
                               and np.array_equal(np.asarray(ms["nodes"], int),
                                                  np.asarray(base["nodes"], int))
                               and abs(float(ms["budget"]) - float(base["budget"]))
                               <= TOL_DT_S
                               and np.isclose(float(ms["eps_final"]),
                                              float(ms["ref_eps"]))
                               and np.isclose(float(ms["warm_eps"]),
                                              float(ms["ref_eps"])))
                    cands["ms"] = _phi_kmh(ms)
                fin = {k: v for k, v in cands.items() if np.isfinite(v)}
                k_best = (max if side == "max" else min)(fin, key=fin.get) if fin else None
                val[(w, cap, side)] = fin[k_best] if fin else np.nan
                src[(w, cap, side)] = k_best
                g = sgn * (cands.get("ms", cands.get("dg", np.nan)) - cands["publ"])
                gain[(w, cap, side)] = g
                extra = (f"{float(ms['dual']):6.2f} {int(ms['iters']):6d} "
                         f"{float(ms['wall_s'])/60:5.1f}" if ms is not None
                         and not ms["failed"] else "")
                print(f"   W{w:>2} {cap:4g} {side:>4} {cands['publ']:7.2f} "
                      f"{cands.get('ms', np.nan):7.2f} {g:+6.2f} "
                      f"{cands.get('c2', np.nan):7.2f} {cands.get('dg', np.nan):7.2f} "
                      f"{val[(w, cap, side)]:7.2f} {str(k_best):>5} {extra}")
    print(f"Q1 every warm lap present, every ms solve converged and within budget: "
          f"{er.ok(q1)}")
    print(f"Q2 every ms solve on the published nodes / budget / eps: {er.ok(q2)}")
    sp_pub, sp_new, r_pub, r_new = {}, {}, {}, {}
    for w in WINDOWS:
        for cap in caps:
            pub = [_phi_kmh(er._load(w, sd, cap, tag_of[cap])) for sd in SIDES]
            sp_pub[(w, cap)] = pub[0] - pub[1]
            sp_new[(w, cap)] = val[(w, cap, "max")] - val[(w, cap, "min")]
        r_pub[w] = sp_pub[(w, 4.0)] / sp_pub[(w, 8.5)]
        r_new[w] = sp_new[(w, 4.0)] / sp_new[(w, 8.5)]
    print("   restated 2-sigma headline (common dT):  W   8.5 MJ publ / new    "
          "4 MJ publ / new    R publ / new")
    for w in WINDOWS:
        print(f"   {'':37}{w:2d}   {sp_pub[(w, 8.5)]:5.1f} / {sp_new[(w, 8.5)]:5.1f}     "
              f"{sp_pub[(w, 4.0)]:5.1f} / {sp_new[(w, 4.0)]:5.1f}     "
              f"{r_pub[w]:4.2f} / {r_new[w]:4.2f}")
    if not (q1 and q2):
        print("GATE: correctness incomplete -- P1-P4 NOT judged; table above is PARTIAL")
    else:
        jobs = ms_jobs(caps)
        o1 = [(w, c) for w, c, sd in jobs if sd == "max" and gain[(w, c, sd)] > P1_MAX_GAIN]
        o2 = [w for w, c, sd in jobs if sd == "min" and c == 8.5
              and gain[(w, c, sd)] > P2_MAX_GAIN]
        o3 = [w for w, c, sd in jobs if sd == "min" and c == 4.0
              and gain[(w, c, sd)] > P3_MAX_GAIN]
        print(f"P1 max-side gain <= {P1_MAX_GAIN:g} km/h; over: {o1}: {er.pred(not o1)}")
        print(f"P2 8.5 MJ min-side gain <= {P2_MAX_GAIN:g} km/h; over: {o2}: "
              f"{er.pred(not o2)}")
        print(f"P3 4 MJ min-side gain <= {P3_MAX_GAIN:g} km/h; over: {o3}: "
              f"{er.pred(not o3)}")
        p4 = (all(abs(r_new[w] / r_pub[w] - 1.0) <= P4_REL for w in (8, 10))
              and r_new[14] >= P4_W14_MIN)
        print(f"P4 restated R within +-{P4_REL:.0%} in W8 / W10 and W14 >= {P4_W14_MIN:g}: "
              f"{er.pred(p4)}")
        big = [(w, c, sd, round(g, 2)) for (w, c, sd), g in gain.items()
               if (w, c, sd) != DIAG and g > TRIGGER_GAIN]
        print("DECISION TRIGGER: " + (f"gain > {TRIGGER_GAIN:g} km/h at {big} -> the "
              "15-window multi-start (20b) is recommended" if big else
              f"no gain > {TRIGGER_GAIN:g} km/h -> output A 2-sigma headline closes"))
    make_ms_figures(gain, sp_pub, sp_new, r_pub, r_new, caps)


def make_ms_figures(gain, sp_pub, sp_new, r_pub, r_new, caps):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    keys = [(w, c, sd) for w in WINDOWS for c in caps for sd in SIDES]
    lim = {("max", 8.5): P1_MAX_GAIN, ("max", 4.0): P1_MAX_GAIN,
           ("min", 8.5): P2_MAX_GAIN, ("min", 4.0): P3_MAX_GAIN}
    figA, ax = plt.subplots(figsize=(11, 4.2))
    x = np.arange(len(keys))
    g = np.array([gain[k] for k in keys])
    cols = ["tab:blue" if k[1] == 8.5 else "tab:orange" for k in keys]
    ax.bar(x, g, color=cols, edgecolor="k", lw=0.5)
    ax.plot(x, [lim[(k[2], k[1])] for k in keys], "k_", ms=18, mew=1.5,
            label="registered limit (P1-P3)")
    ax.axhline(0.0, color="k", lw=0.6)
    for i, k in enumerate(keys):
        if k == DIAG:
            ax.text(i, g[i], " 19a", ha="center", va="bottom", fontsize=7)
    ax.set_xticks(x)
    ax.set_xticklabels([f"W{w}\n{c:g} {sd}" for w, c, sd in keys], fontsize=7)
    ax.set_ylabel("gain over published 2$\\sigma$ [km/h]")
    ax.set_title("Multi-start (validation): second start from the d4 lap, ds 6, common "
                 "$\\delta T$ (blue 8.5 MJ, orange 4 MJ; W14 4 MJ min = 19a diagnostic)")
    ax.grid(alpha=0.3, axis="y")
    ax.legend(fontsize=8)
    figA.tight_layout()
    fa = HERE / "envelope_multistart_validation.png"
    figA.savefig(fa, dpi=130)
    plt.close(figA)

    figB, ax = plt.subplots(figsize=(10, 4.4))
    x = np.arange(len(WINDOWS))
    bars = [(8.5, "publ"), (8.5, "new"), (4.0, "publ"), (4.0, "new")]
    wdt = 0.8 / len(bars)
    ccol = {8.5: "tab:blue", 4.0: "tab:orange"}
    for k, (cap, which) in enumerate(bars):
        sp = sp_pub if which == "publ" else sp_new
        ax.bar(x + (k - 1.5) * wdt, [sp[(w, cap)] for w in WINDOWS], wdt,
               color=ccol[cap], hatch="" if which == "publ" else "//", edgecolor="k",
               lw=0.5, label=f"{cap:g} MJ, {'published' if which == 'publ' else 'restated'}")
    top = max(max(sp_pub.values()), max(sp_new.values()))
    for j, w in enumerate(WINDOWS):
        ax.text(x[j], 1.04 * top, f"R {r_pub[w]:.2f} -> {r_new[w]:.2f}", ha="center",
                fontsize=8)
    ax.set_ylim(0, 1.15 * top)
    ax.set_xticks(x)
    ax.set_xticklabels([f"W{w}" for w in WINDOWS])
    ax.set_ylabel(r"$\varphi_{max} - \varphi_{min}$ [km/h]")
    ax.set_title(f"Output A headline restated after the second start ({mc.VERSION}, T2, "
                 f"Suzuka Q, ds 6, common $\\delta T$)")
    ax.grid(alpha=0.3, axis="y")
    ax.legend(fontsize=8, ncol=2, loc="lower right")
    figB.tight_layout()
    fb = HERE / "envelope_multistart_engineering.png"
    figB.savefig(fb, dpi=130)
    plt.close(figB)
    print(f"figures: {fa.name}, {fb.name} in scripts/")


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
    diag_section(caps)
    ms_section(caps)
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
    ap.add_argument("mode", choices=("run", "diag", "ms", "report"))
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
    elif a.mode == "ms":
        run_ms(caps, a.force, a.verbose)
    elif a.mode == "diag":
        diag(caps, a.force, a.verbose)
    else:
        report(caps)


if __name__ == "__main__":
    main()