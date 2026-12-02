"""D-A output A, T2: hazard-envelope solves per window, R26 Suzuka Q, ds 6 m.

For a window W (hazard/windows.py, the committed Group-3 criterion, built by
hazard_windows_suzuka.build_windows) and a recharge cap, the reference is the
best-of-K legal-optimal lap at ds 6 (mesh_convergence.load_best). The envelope solve
(collocation.py, envelope mode; Haimes, Lasdon & Wismer 1971; Miettinen 1999 s3.2)
raises ("max") or lowers ("min") the peak speed over W subject to every legal
constraint and

    T(L) + eps_f R  <=  J*_reg + dT,          dT = n_sigma * sigma (D-A 2a),

sigma the pre-registered noise floor of that cap at ds 6 (noise_floor.lap_sigma:
sample sd, ddof 1, of the K = 8 starts). The exact max v over W is reported (phi).

Local optima (D-A decision 5, option c). Every envelope result is a local optimum, so
output A is an INNER bound (the true max-side peak is >= the one found; the true
min-side peak <= it). Solve tags:

    d1  dT = 1 sigma, warm-started from the reference          (also the 1-sigma
                                                                sensitivity, D-A 2a)
    d2  dT = 2 sigma, warm-started from the reference          ("direct")
    c2  dT = 2 sigma, warm-started from d1                     ("continuation")

The 2-sigma result is the more extreme of d2 and c2. Pre-registered decision rule:
if |phi_d2 - phi_c2| <= 1 km/h for every (cap, side) of the PILOT window (W8), the
full run uses d2 + d1 only; otherwise every window runs d1, d2 and c2.

Termination (D-A decision 7). At 4 MJ the envelope solves reach a feasible point
(constraint violation 1e-14) with a flat objective, but the dual infeasibility crawls
(~one decade per 3000 iterations at the barrier floor, full Newton steps) -- the
signature of degenerate active constraints (budget, recharge cap, SoC window). They
therefore stop at IPOPT's 'acceptable' level under criteria pre-registered here
(ACCEPTABLE); the strict tol stays in force and a solve that meets it reports
Solve_Succeeded. Every result records its return_status. Validation (registered before
use): on the two logged 4 MJ max-side runs the acceptable stop must land within 0.1 km/h
of the 5000-iteration objective. (The old line "reference and mesh solves are
untouched (strict)" was never true: IPOPT's default acceptable heuristic was on in
every solve -- Debug #29. Since v15 every reference / mesh solve uses these criteria
too: collocation.ACCEPTABLE_TIGHT.)

The reference .npz carries no elapsed-time array; its t(s) is rebuilt by the
trapezoid of 1/v, rescaled so t(L) equals the saved lap time. It is only the initial
guess for the T state; the budget uses the saved j_reg exactly.

A-priori, PILOT (W8, both caps, both sides; registered before the run, Rule 13):
  A1  the budget binds at every solve (J_reg >= budget - 1e-5 s)
  A2  max-side lift phi(2 sigma) - phi_ref: 8.5 MJ in [5, 25] km/h, 4 MJ in [2, 15]
      (the K = 8 laps already differ by ~20 km/h near 3440 m within ~86 ms)
  A3  min-side drop >= max-side lift, each cap (synthetic hairpin: 3.45 vs 0.81 m/s)
  A4  phi moves further from phi_ref at 2 sigma than at 1 sigma, each (cap, side)
  A5  the decision rule trips: |phi_d2 - phi_c2| > 1 km/h in at least one (cap, side)
Correctness (PASS/FAIL): C1 every solve succeeds; C2 every budget is satisfied
(J_reg <= budget + 1e-5 s); C3 every solve is at least as extreme as the reference,
to within the LSE bias (max: phi >= phi_ref - b; min: phi <= phi_ref + b).

Two modes:
  run    : solve every missing (window, cap, side, tag); resumable, one .npz each in
           data/envelope/<VERSION>-<MODEL_FORM>/ (gitignored). A failed solve is
           recorded, not retried. c2 needs its d1.
  Diagnostics: --caps / --sides / --tags select solves; --verbose prints the IPOPT log;
           --diag writes *_diag.npz (the original records and the report are untouched).
  report : judge C1-C3 and A1-A5 (pilot window), print the table and the decision
           rule, and write Figure A (validation: phi vs dT with the budget dual as
           the local slope, envelope theorem) and Figure B (engineering: v(s) through
           each window, reference vs 2-sigma max / min) into scripts/.

4-sigma sensitivity (D-A 2a, decision 8b; tag d4, dT = 4 sigma of the cap's own noise
floor, warm-started from the reference like d1 / d2). The d2 lap satisfies the 4-sigma
budget, so it is a legal inner bound at 4 sigma: the reported 4-sigma value is the more
extreme of d4 and the 2-sigma result (option b). A d4 less extreme than d2 by more than
G2_TOL_KMH is a local optimum, recorded. Registered before the run:
  G1  (correctness) every d4 solve run and converged (ok or acc), within budget, at
      least as extreme as the reference (C1-C3 restricted to d4)
  G2  d4 at least as extreme as d2 - 0.1 km/h in >= 58 of the 60 solves
  G3  each 4-sigma spread within +-25 % of s2^2 / s1 (the power law through the
      window's own 1- and 2-sigma spreads, extrapolated to 4 sigma)
  G4  8.5 MJ, W8 / W10 / W14: max-side lift over the reference < 10 km/h
  G5  W13 both caps, and W12 at 8.5 MJ: max-side budget not binding at 4 sigma, and
      the W13 max-side peak equal to its 2-sigma value (157.9 km/h) within 0.1 km/h
  G6  8.5 MJ, W8 / W10 / W14: min-side drop >= max-side lift

Run (pilot):
  .venv\\Scripts\\python -u scripts\\envelope_run.py run --windows 8 > data\\envelope_pilot_run.txt 2>&1
  .venv\\Scripts\\python scripts\\envelope_run.py report --windows 8 > data\\envelope_pilot_report.txt 2>&1
Run (4 sigma, longest window first):
  .venv\\Scripts\\python -u scripts\\envelope_run.py run --windows 10 14 8 5 7 11 1 3 2 9 0 4 6 13 12 --tags d4 > data\\envelope_d4_run.txt 2>&1
  .venv\\Scripts\\python scripts\\envelope_run.py report --windows 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 > data\\envelope_d4_report.txt 2>&1
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import mesh_convergence as mc  # noqa: E402
import noise_floor as nf  # noqa: E402

DS = 6.0                                    # m; envelope mesh (= noise-floor mesh)
# tag: (n_sigma, warm tag, sigma basis). "own" = this cap's sigma; "common" = the
# smallest sigma over the caps, the same dT for every cap (D-A decision 9: like-for-
# like cap comparison). d4 = the 4-sigma sensitivity (D-A 2a; decision 8b).
TAGS = {"d1": (1.0, None, "own"), "d2": (2.0, None, "own"), "c2": (2.0, "d1", "own"),
        "x2": (2.0, None, "common"), "d4": (4.0, None, "own")}
DEFAULT_TAGS = ("d1", "d2", "c2")
SIDES = ("max", "min")
PILOT_WINDOW = 8                            # contains the 5e non-uniqueness site
GAP_RULE_KMH = 1.0                          # decision rule (reference uniqueness
                                            # within the main group of the K laps)
TOL_BUDGET_S = 1e-5                         # s; budget satisfaction / binding
LSE_BIAS_MS = 0.1                           # m/s; EnvelopeSpec default, disclosed
# D-A decision 7, pre-registered; one source, in the kernel (the v15 policy)
from stresstest.physics.collocation import ACCEPTABLE_TIGHT as ACCEPTABLE  # noqa: E402
STATUS_SHORT = {"Solve_Succeeded": "ok", "Solved_To_Acceptable_Level": "acc"}
LIFT_BAND_KMH = {8.5: (5.0, 25.0), 4.0: (2.0, 15.0)}   # A2
# Common-dT pass (D-A decision 9), registered before it:
#   X1 every x2 solve converges; C2 and C3 hold
#   X2 the windows where the 4 MJ spread >= the 8.5 MJ spread at the common dT are
#      exactly {W8, W10, W14} (W13 may join: power-law estimate 9.8 vs 9.5 km/h)
#   X3 each 8.5 MJ x2 spread is within +-25 % of the power law through its d1 and d2
#      spreads, s(dT) = s1 (dT / dT1)^p, p = ln(s2/s1)/ln(2)
X2_SET, X2_MAYBE, X3_REL = (8, 10, 14), (13,), 0.25
# Full run (D-A decision 5 applied: d1 + d2 in every window), registered before it:
#   F1 every solve converges (ok or acc); F2 C2 and C3 hold in every window
#   F3 at each cap the largest 2-sigma spread (phi_max - phi_min) is in W8, W10 or W14
#   F4 every short window (W0, W4, W6, W9, W12, W13; <= 135 m) has spread < 5 km/h
#   F5 4 MJ spread >= 8.5 MJ spread in >= 3 of W5, W7, W10, W14
N_WINDOWS = 15
F3_LONG, F4_SHORT, F5_SET = (8, 10, 14), (0, 4, 6, 9, 12, 13), (5, 7, 10, 14)
F4_MAX_KMH, F5_MIN_COUNT = 5.0, 3
# 4-sigma pass (see the module docstring, G1-G6), registered before it
G2_TOL_KMH, G2_MIN_COUNT = 0.1, 58
G3_REL = 0.25
G4_SET, G4_MAX_LIFT_KMH = (8, 10, 14), 10.0
G5_SLACK = ((13, 4.0), (13, 8.5), (12, 8.5))   # (window, cap): max side non-binding
G5_PEAK_W, G5_PEAK_KMH, G5_PEAK_TOL_KMH = 13, 157.9, 0.1
G6_SET = (8, 10, 14)
BASE_TAGS = ("d1", "d2", "c2")              # the tags F1 / F2 were registered on
MS_TO_KMH = 3.6
OUT_ROOT = HERE.parent / "data" / "envelope"
OUT = OUT_ROOT / "R26"                      # set in main() per version / force model


def _fname(w, side, cap, tag, diag=False):
    """One solve's result file; diag=True is a diagnostic re-solve, kept apart so the
    original record stands (the report never reads _diag files)."""
    return OUT / f"ds{DS:g}_W{w:02d}_{side}_r{cap:g}_{tag}{'_diag' if diag else ''}.npz"


def pred(flag):
    return "PASS" if flag else "PREDICTION MISSED (recorded)"


def ok(flag):
    return "PASS" if flag else "FAIL"


def result_from_npz(d):
    """CollocationResult from a saved lap (reference or envelope). A reference lap
    has no t array: rebuilt by the trapezoid of 1/v, rescaled to the saved lap time
    (initial guess only)."""
    from stresstest.physics.collocation import CollocationResult
    s, v = np.asarray(d["s"], float), np.asarray(d["v"], float)
    if "t" in d:
        t = np.asarray(d["t"], float)
    else:
        t = np.concatenate(([0.0], np.cumsum(0.5 * np.diff(s) * (1.0 / v[:-1]
                                                                  + 1.0 / v[1:]))))
        t *= float(d["lap"]) / t[-1]
    E = np.asarray(d["E"], float)
    return CollocationResult(
        s=s, v=v, E=E, t=t, p_k=np.asarray(d["p_k"], float),
        p_ice=np.asarray(d["p_ice"], float), f_x=np.asarray(d["f_x"], float),
        lap_time_s=float(d["lap"]), deploy_mj=float(d["deploy"]),
        harvest_mj=float(d["harvest"]), e_drawdown_mj=float(E[0] - E.min()),
        recharge_cap_mj=float(d.get("recharge_cap", np.nan)),
        eps_final=float(d["eps_final"]), iters=int(d["iters"]),
        success=bool(d["success"]), recharge_shadow_s_per_mj=float(d["shadow"]),
        p_km=np.asarray(d["p_km"], float), f_xm=np.asarray(d["f_xm"], float),
        reg_penalty=float(d["reg_penalty"]), j_reg=float(d["j_reg"]),
        return_status=str(d.get("status", "")))


def reference(cap):
    d, start = mc.load_best(mc.OUT, DS, cap)
    return result_from_npz(d), start


def _load(w, side, cap, tag):
    f = _fname(w, side, cap, tag)
    if not f.exists():
        return None
    d = dict(np.load(f, allow_pickle=False))
    from stresstest.physics.setup_stamp import check_stamp
    check_stamp(d, f.name)                # a stale lap raises, failed or not
    return {k: (v.item() if np.ndim(v) == 0 else v) for k, v in d.items()}


def run(windows, caps, force, sides=SIDES, tags=DEFAULT_TAGS, verbose=False,
        diag=False, sweep_caps=None):
    """sweep_caps: every cap of the rulebook sweep. The common-dT basis is the
    smallest sigma over THESE, not over the caps selected for this run (--caps)."""
    from stresstest.physics import collocation as co
    from collocate_gate1 import collo_world
    from hazard_windows_suzuka import build_windows

    b = build_windows()
    wins = {w.index: w for w in b["wins"]}
    bad = [w for w in windows if w not in wins]
    if bad:
        raise ValueError(f"no window(s) {bad}; windows are 0..{len(wins) - 1}")
    ctx = mc.setup()
    s_c, kappa_c, theta_c, _ = collo_world(ctx["world"], DS)
    if not np.allclose(s_c, b["s_c"]):
        raise ValueError("window mesh and solve mesh differ")
    OUT.mkdir(parents=True, exist_ok=True)
    refs = {}
    sig_common = min(nf.lap_sigma(c)[0] for c in (sweep_caps or caps))
    for cap in caps:
        ref, start = reference(cap)
        if not np.allclose(ref.s, s_c):
            raise ValueError(f"{cap:g} MJ reference is not on the ds-{DS:g} mesh")
        sig, laps = nf.lap_sigma(cap)
        refs[cap] = (ref, start, sig)
        print(f"--- {cap:g} MJ: reference {ref.lap_time_s:.3f} s ({start}), "
              f"J*_reg {ref.j_reg:.6f} s, sigma {sig*1e3:.1f} ms over {len(laps)} laps",
              flush=True)
    # windows outermost, in the order given (longest first for the full run), so an
    # interrupted run leaves whole windows done at every cap
    for wi in windows:
        win = wins[wi]
        for cap in caps:
            ref, start, sig = refs[cap]
            for side in sides:
                for tag in tags:
                    n_sig, warm_tag, basis = TAGS[tag]
                    if basis == "common" and np.isclose(sig, sig_common):
                        print(f"   W{wi} {side} {cap:g} MJ {tag}: same dT as d2 for this "
                              f"cap -- d2 is used", flush=True)
                        continue
                    f = _fname(wi, side, cap, tag, diag)
                    if mc.stamped_exists(f) and not (force or diag):
                        continue
                    if verbose:
                        print(f"\n##### W{wi} {side} {cap:g} MJ {tag} -- IPOPT log #####",
                              flush=True)
                    if warm_tag is None:
                        warm = ref
                    else:
                        dw = _load(wi, side, cap, warm_tag)
                        if dw is None or dw["failed"] or not dw["success"]:
                            print(f"   W{wi} {side} {cap:g} MJ {tag}: skipped "
                                  f"({warm_tag} missing or failed)", flush=True)
                            continue
                        warm = result_from_npz(dw)
                    d_t = n_sig * (sig if basis == "own" else sig_common)
                    spec = co.EnvelopeSpec(nodes=np.asarray(win.nodes, int), sense=side,
                                           j_budget=ref.j_reg + d_t, eps=ref.eps_final)
                    meta = dict(window=wi, sense=side, recharge_cap=cap, tag=tag,
                                n_sigma=n_sig, sigma=sig, delta_t=d_t, basis=basis,
                                sigma_common=sig_common,
                                budget=spec.j_budget, ref_start=start,
                                ref_lap=ref.lap_time_s, ref_jreg=ref.j_reg,
                                warm_tag=warm_tag or "ref",
                                nodes=np.asarray(win.nodes, int),
                                model_form=co.MODEL_FORM, **ctx["stamp"])
                    t0 = time.perf_counter()
                    try:
                        r = co.solve_collocation(
                            s_c, kappa_c, theta_c, ctx["m"], ctx["grip"].mu,
                            ctx["grip"].q_l, recharge_cap_mj=cap, v_warm=ref.v,
                            pk_warm=ref.p_k, soc_window_mj=ctx["soc"],
                            ers_abs_cap_kw=ctx["ers"], q_d=ctx["q_d"], polish=True,
                            max_iter=mc.MAX_ITER, verbose=verbose, envelope=spec,
                            warm=warm, ipopt_options=ACCEPTABLE, **ctx["tables"])
                    except RuntimeError as e:      # recorded, not retried
                        wall = time.perf_counter() - t0
                        np.savez(f, failed=True, wall_s=wall, msg=str(e)[:500], **meta)
                        msg = str(e)
                        status = (msg.split("return_status is ")[-1].strip()
                                  if "return_status is " in msg else msg[-120:])
                        print(f"   W{wi} {side} {cap:g} MJ {tag}: FAILED after "
                              f"{wall/60:.1f} min ({status})", flush=True)
                        continue
                    wall = time.perf_counter() - t0
                    mc.check_grid(r.v, ctx, f"W{wi} {side} {cap:g} MJ {tag}")  # decision 36 (c)
                    np.savez(f, failed=False, wall_s=wall, s=r.s, v=r.v, E=r.E, t=r.t,
                             p_k=r.p_k, p_ice=r.p_ice, f_x=r.f_x, p_km=r.p_km,
                             f_xm=r.f_xm, lap=r.lap_time_s, j_reg=r.j_reg,
                             reg_penalty=r.reg_penalty, eps_final=r.eps_final,
                             iters=r.iters, success=r.success, phi=r.phi_exact_ms,
                             dual=r.budget_dual, deploy=r.deploy_mj,
                             harvest=r.harvest_mj, shadow=r.recharge_shadow_s_per_mj,
                             status=r.return_status, **meta)
                    phi_ref = float(np.max(ref.v[win.nodes]))
                    print(f"   W{wi} {side} {cap:g} MJ {tag} (dT {d_t*1e3:.1f} ms, warm "
                          f"{warm_tag or 'ref'}): phi {r.phi_exact_ms*MS_TO_KMH:.1f} "
                          f"km/h (ref {phi_ref*MS_TO_KMH:.1f}), slack "
                          f"{spec.j_budget - r.j_reg:+.1e} s, dual {r.budget_dual:.2f}, "
                          f"iters {r.iters}, {r.return_status} "
                          f"({wall/60:.1f} min)", flush=True)


def required_tags(wi):
    """Solves the protocol requires in a window: d1, d2, c2 in the pilot window; d1 and
    d2 elsewhere (D-A decision 5: the pilot rule did not trip)."""
    return DEFAULT_TAGS if wi == PILOT_WINDOW else ("d1", "d2")


def report(windows, caps):
    print(f"=== envelope ({mc.VERSION}, ds {DS:g} m, windows {windows}) ===")
    res, refs = {}, {}
    c1 = c2 = c3 = True
    b1 = b2 = b3 = True                     # C1-C3 over BASE_TAGS only (F1 / F2 scope)
    a1 = True
    for cap in caps:
        ref, start = reference(cap)
        refs[cap] = (ref, start)
        sig = nf.lap_sigma(cap)[0]
        for wi in windows:
            for side in SIDES:
                for tag in TAGS:
                    d = _load(wi, side, cap, tag)
                    res[(wi, cap, side, tag)] = d
        print(f"--- {cap:g} MJ: reference {ref.lap_time_s:.3f} s ({start}); sigma "
              f"{sig*1e3:.1f} ms -> dT 1 sigma {sig*1e3:.1f}, 2 sigma {2*sig*1e3:.1f} ms")
        print(f"   {'W':>3} {'side':>4} {'tag':>3} {'phi km/h':>9} {'d ref':>7} "
              f"{'slack s':>9} {'dual':>7} {'iters':>6} {'min':>5}  status "
              f"(ok = strict tol, acc = pre-registered acceptable)")
        for wi in windows:
            for side in SIDES:
                d0 = next((res[(wi, cap, side, t)] for t in TAGS
                           if res[(wi, cap, side, t)] is not None), None)
                if d0 is None:
                    print(f"   W{wi:>2} {side:>4}  -- not run --")
                    c1 = b1 = False
                    continue
                nodes = np.asarray(d0["nodes"], int)
                phi_ref = float(np.max(ref.v[nodes]))
                print(f"   W{wi:>2} {side:>4} ref {phi_ref*MS_TO_KMH:9.1f}")
                for tag in TAGS:
                    d = res[(wi, cap, side, tag)]
                    base = tag in BASE_TAGS
                    if d is None:
                        if tag in required_tags(wi):
                            print(f"   W{wi:>2} {side:>4} {tag:>3}  -- not run --")
                            c1 = b1 = False
                        continue
                    if d["failed"]:
                        print(f"   W{wi:>2} {side:>4} {tag:>3}  FAILED "
                              f"({d['wall_s']/60:.1f} min)")
                        c1 = False
                        b1 = b1 and not base
                        continue
                    slack = float(d["budget"]) - float(d["j_reg"])
                    dphi = (float(d["phi"]) - phi_ref) * MS_TO_KMH
                    k1 = bool(d["success"])
                    k2 = slack >= -TOL_BUDGET_S
                    if side == "max":
                        k3 = float(d["phi"]) >= phi_ref - LSE_BIAS_MS
                    else:
                        k3 = float(d["phi"]) <= phi_ref + LSE_BIAS_MS
                    c1, c2, c3 = c1 and k1, c2 and k2, c3 and k3
                    if base:
                        b1, b2, b3 = b1 and k1, b2 and k2, b3 and k3
                    if wi == PILOT_WINDOW and tag in DEFAULT_TAGS:
                        a1 &= slack <= TOL_BUDGET_S
                    print(f"   W{wi:>2} {side:>4} {tag:>3} {float(d['phi'])*MS_TO_KMH:9.1f} "
                          f"{dphi:+7.1f} {slack:+9.1e} {float(d['dual']):7.2f} "
                          f"{int(d['iters']):6d} {d['wall_s']/60:5.1f}  "
                          f"{STATUS_SHORT.get(str(d.get('status', '')), 'ok' if d['success'] else 'NOT CONVERGED') if d['success'] else 'NOT CONVERGED'}")
    print(f"C1 every solve run and converged: {ok(c1)}")
    print(f"C2 every budget satisfied (J_reg <= budget + {TOL_BUDGET_S:g} s): {ok(c2)}")
    print(f"C3 every solve at least as extreme as the reference (LSE bias "
          f"{LSE_BIAS_MS*MS_TO_KMH:.2f} km/h): {ok(c3)}")

    def phi(wi, cap, side, tag):
        d = res.get((wi, cap, side, tag))
        if d is None or d["failed"] or not d["success"]:
            return np.nan
        return float(d["phi"]) * MS_TO_KMH

    if PILOT_WINDOW in windows:
        wi = PILOT_WINDOW
        print(f"--- pilot W{wi}: predictions and the decision rule ---")
        print(f"A1 budget binds at every solve (slack <= {TOL_BUDGET_S:g} s): {pred(a1)}")
        gaps = []
        for cap in caps:
            ref = refs[cap][0]
            d0 = res.get((wi, cap, "max", "d1")) or res.get((wi, cap, "max", "d2"))
            if d0 is None:
                continue
            phi_ref = float(np.max(ref.v[np.asarray(d0["nodes"], int)])) * MS_TO_KMH
            ext = {}
            for side in SIDES:
                p1, pd, pc = (phi(wi, cap, side, t) for t in ("d1", "d2", "c2"))
                pick = np.nanmax if side == "max" else np.nanmin
                p2 = pick([pd, pc]) if np.isfinite([pd, pc]).any() else np.nan
                ext[side] = (p1, p2)
                gap = abs(pd - pc)
                gaps.append(gap)
                print(f"   {cap:g} MJ {side}: 1 sigma {p1:.1f}, 2 sigma direct {pd:.1f} / "
                      f"continuation {pc:.1f} km/h -> |gap| {gap:.2f} km/h")
            lift = ext["max"][1] - phi_ref
            drop = phi_ref - ext["min"][1]
            lo, hi = LIFT_BAND_KMH[cap]
            print(f"A2 [{cap:g}] max-side lift {lift:+.1f} km/h in [{lo:g}, {hi:g}]: "
                  f"{pred(lo <= lift <= hi)}")
            print(f"A3 [{cap:g}] min-side drop {drop:.1f} >= max-side lift {lift:.1f} "
                  f"km/h: {pred(drop >= lift)}")
            a4 = (ext["max"][1] >= ext["max"][0]) and (ext["min"][1] <= ext["min"][0])
            print(f"A4 [{cap:g}] further from the reference at 2 sigma than at 1 sigma, "
                  f"both sides: {pred(a4)}")
        if gaps and np.isfinite(gaps).all():
            trips = max(gaps) > GAP_RULE_KMH
            print(f"A5 decision rule trips (some |gap| > {GAP_RULE_KMH:g} km/h; max "
                  f"{max(gaps):.2f}): {pred(trips)}")
            print("DECISION RULE -> full run: "
                  + ("d1, d2 and c2 in every window (option b)" if trips
                     else "d1 and d2 only (option a + 1 sigma)"))
        else:
            print("DECISION RULE: incomplete pilot (a solve missing or failed) -- "
                  "not applied")
    if sorted(windows) == list(range(N_WINDOWS)):
        print("--- full run: 2-sigma spread phi_max - phi_min per window [km/h] ---")
        spread = {}
        for cap in caps:
            for wi in windows:
                mx = np.nanmax([phi(wi, cap, "max", t) for t in ("d2", "c2")])
                mn = np.nanmin([phi(wi, cap, "min", t) for t in ("d2", "c2")])
                spread[(wi, cap)] = mx - mn
        print("   W  " + "  ".join(f"{c:>7g} MJ" for c in caps))
        for wi in windows:
            print(f"  {wi:2d}  " + "  ".join(f"{spread[(wi, c)]:10.1f}" for c in caps))
        print(f"F1 every solve converged (ok or acc; tags {list(BASE_TAGS)}): {pred(b1)}")
        print(f"F2 C2 and C3 in every window (tags {list(BASE_TAGS)}): {pred(b2 and b3)}")
        for cap in caps:
            top = max(windows, key=lambda w: np.nan_to_num(spread[(w, cap)], nan=-1.0))
            print(f"F3 [{cap:g}] largest spread in W{top} ({spread[(top, cap)]:.1f} km/h; "
                  f"expected one of {list(F3_LONG)}): {pred(top in F3_LONG)}")
            big = [w for w in F4_SHORT if not spread[(w, cap)] < F4_MAX_KMH]
            print(f"F4 [{cap:g}] short windows with spread >= {F4_MAX_KMH:g} km/h: {big}: "
                  f"{pred(not big)}")
        if 8.5 in caps and 4.0 in caps:
            n5 = sum(spread[(w, 4.0)] >= spread[(w, 8.5)] for w in F5_SET)
            print(f"F5 4 MJ spread >= 8.5 MJ spread in {n5} of {list(F5_SET)} (need >= "
                  f"{F5_MIN_COUNT}): {pred(n5 >= F5_MIN_COUNT)}")
        make_summary_figure(windows, caps, spread)
    if any(res.get((w, c, sd, "x2")) is not None for w in windows for c in caps
           for sd in SIDES):
        common_dt_section(windows, caps, res, phi)
    if any(res.get((w, c, sd, "d4")) is not None for w in windows for c in caps
           for sd in SIDES):
        sigma4_section(windows, caps, refs, res, phi)
    make_figures(windows, caps, refs, res)


def sigma4_section(windows, caps, refs, res, phi):
    """D-A 2a / decision 8b: the 4-sigma sensitivity, option (b): the 4-sigma value is
    the more extreme of d4 and the 2-sigma result (d2, or c2 where it exists), since
    the 2-sigma lap is feasible under the larger budget."""
    print("--- 4 sigma (tag d4, own sigma; option b: 4-sigma value = more extreme of d4 "
          "and the 2-sigma result) ---")
    g1, n_req, n_nest, local = True, 0, 0, []
    ext, sp, est, lift, drop, slack_d4 = {}, {}, {}, {}, {}, {}
    for cap in caps:
        ref = refs[cap][0]
        for wi in windows:
            for side in SIDES:
                n_req += 1
                d = res.get((wi, cap, side, "d4"))
                if d is None or d["failed"] or not d["success"]:
                    g1 = False
                    print(f"   W{wi:>2} {cap:g} MJ {side}: d4 "
                          f"{'not run' if d is None else 'FAILED / not converged'}")
                    ext[(wi, cap, side)] = np.nan
                    continue
                sl = float(d["budget"]) - float(d["j_reg"])
                slack_d4[(wi, cap, side)] = sl
                phi_ref = float(np.max(ref.v[np.asarray(d["nodes"], int)]))
                p4 = float(d["phi"])
                g1 &= sl >= -TOL_BUDGET_S
                g1 &= (p4 >= phi_ref - LSE_BIAS_MS) if side == "max" else \
                      (p4 <= phi_ref + LSE_BIAS_MS)
                p4 *= MS_TO_KMH
                pick = np.nanmax if side == "max" else np.nanmin
                two = [phi(wi, cap, side, t) for t in ("d2", "c2")]
                p2 = pick(two) if np.isfinite(two).any() else np.nan
                sgn = 1.0 if side == "max" else -1.0
                if np.isfinite(p2) and sgn * (p4 - p2) >= -G2_TOL_KMH:
                    n_nest += 1
                elif np.isfinite(p2):
                    local.append((wi, cap, side, round(float(p4 - p2), 2)))
                ext[(wi, cap, side)] = pick([p4, p2])
        for wi in windows:
            d0 = res.get((wi, cap, "max", "d4")) or res.get((wi, cap, "max", "d2"))
            phi_ref = (float(np.max(ref.v[np.asarray(d0["nodes"], int)])) * MS_TO_KMH
                       if d0 is not None else np.nan)
            mx, mn = ext[(wi, cap, "max")], ext[(wi, cap, "min")]
            sp[(wi, cap)] = mx - mn
            lift[(wi, cap)], drop[(wi, cap)] = mx - phi_ref, phi_ref - mn
            s1 = phi(wi, cap, "max", "d1") - phi(wi, cap, "min", "d1")
            s2 = (np.nanmax([phi(wi, cap, "max", t) for t in ("d2", "c2")])
                  - np.nanmin([phi(wi, cap, "min", t) for t in ("d2", "c2")]))
            est[(wi, cap)] = (s2 * s2 / s1, s1, s2)
    print("   W  " + "  ".join(f"{c:g} MJ: 1s / 2s / 4s  est  lift  drop"
                               for c in caps))
    for wi in windows:
        row = []
        for c in caps:
            e, s1, s2 = est[(wi, c)]
            row.append(f"{s1:5.1f} {s2:5.1f} {sp[(wi, c)]:5.1f} {e:5.1f} "
                       f"{lift[(wi, c)]:+5.1f} {drop[(wi, c)]:5.1f}")
        print(f"  {wi:2d}  " + "     ".join(row))
    print(f"G1 every d4 solve run, converged, within budget, at least as extreme as the "
          f"reference ({n_req} required): {ok(g1)}")
    print(f"G2 d4 at least as extreme as the 2-sigma result - {G2_TOL_KMH:g} km/h in "
          f"{n_nest} of {n_req} (need >= {G2_MIN_COUNT}); local optima {local}: "
          f"{pred(n_nest >= G2_MIN_COUNT)}")
    off = [(w, c, round(float(sp[(w, c)] / est[(w, c)][0] - 1.0), 2)) for c in caps
           for w in windows
           if not abs(sp[(w, c)] / est[(w, c)][0] - 1.0) <= G3_REL]
    print(f"G3 4-sigma spread within +-{G3_REL:.0%} of s2^2/s1; outside (W, cap, rel): "
          f"{off}: {pred(not off)}")
    if 8.5 in caps:
        g4 = [(w, round(float(lift[(w, 8.5)]), 1)) for w in G4_SET if w in windows]
        print(f"G4 [8.5] max-side lift < {G4_MAX_LIFT_KMH:g} km/h on {list(G4_SET)}: "
              f"{g4}: {pred(all(v < G4_MAX_LIFT_KMH for _, v in g4))}")
        g6 = [(w, round(float(drop[(w, 8.5)]), 1), round(float(lift[(w, 8.5)]), 1)) for w in G6_SET
              if w in windows]
        print(f"G6 [8.5] min-side drop >= max-side lift on {list(G6_SET)} (W, drop, "
              f"lift): {g6}: {pred(all(a >= b for _, a, b in g6))}")
    g5s = [(w, c, slack_d4.get((w, c, "max"), np.nan)) for w, c in G5_SLACK
           if w in windows and c in caps]
    g5a = all(np.isfinite(s) and s > TOL_BUDGET_S for _, _, s in g5s)
    pk = [(c, round(float(ext[(G5_PEAK_W, c, "max")]), 2)) for c in caps
          if G5_PEAK_W in windows]
    g5b = all(abs(v - G5_PEAK_KMH) <= G5_PEAK_TOL_KMH for _, v in pk)
    print(f"G5 max side non-binding at 4 sigma (W, cap, slack s): "
          f"{[(w, c, f'{s:.1e}') for w, c, s in g5s]}; W{G5_PEAK_W} peak "
          f"{G5_PEAK_KMH:g} +- {G5_PEAK_TOL_KMH:g} km/h: {pk}: {pred(g5a and g5b)}")
    make_sigma4_figure(windows, caps, sp, est)


def make_sigma4_figure(windows, caps, sp, est):
    """Validation + engineering of the 4-sigma pass: per window, the spread at 1, 2
    and 4 sigma, and the registered power-law estimate with its G3 band."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axs = plt.subplots(len(caps), 1, figsize=(11, 3.6 * len(caps)), squeeze=False)
    x = np.arange(len(windows))
    wdt = 0.27
    for ax, cap in zip(axs[:, 0], caps):
        s1 = [est[(w, cap)][1] for w in windows]
        s2 = [est[(w, cap)][2] for w in windows]
        s4 = [sp[(w, cap)] for w in windows]
        e = np.array([est[(w, cap)][0] for w in windows])
        ax.bar(x - wdt, s1, wdt, color="0.75", label=r"1$\sigma$")
        ax.bar(x, s2, wdt, color="0.5", label=r"2$\sigma$")
        ax.bar(x + wdt, s4, wdt, color="tab:red", label=r"4$\sigma$ (option b)")
        ax.errorbar(x + wdt, e, yerr=G3_REL * e, fmt="k_", ms=10, capsize=3, lw=0.8,
                    label=rf"G3: $s_2^2/s_1$ $\pm${G3_REL:.0%}")
        top = np.nanmax(np.concatenate((e * (1 + G3_REL), s4)))
        if np.isfinite(top):
            ax.set_ylim(0.0, 1.22 * top)             # headroom for the legend
        ax.set_xticks(x)
        ax.set_xticklabels([f"W{w}" for w in windows])
        ax.set_ylabel(r"$\varphi_{max} - \varphi_{min}$ [km/h]")
        ax.set_title(f"{cap:g} MJ: peak-speed spread vs lap-time budget (own $\\sigma$)")
        ax.grid(alpha=0.3, axis="y")
        ax.legend(fontsize=7, ncol=4)
    axs[-1, 0].set_xlabel("hazard window")
    fig.suptitle(f"Output A ({mc.VERSION}, T2, Suzuka Q): 4-sigma sensitivity")
    fig.tight_layout()
    f = HERE / "envelope_4sigma_engineering.png"
    fig.savefig(f, dpi=130)
    plt.close(fig)
    print(f"figure: {f.name} in scripts/")


def common_dt_section(windows, caps, res, phi):
    """D-A decision 9: both caps at the same dT (2 sigma of the smallest-sigma cap).
    For that cap x2 IS d2 (not re-solved)."""
    sig = {c: nf.lap_sigma(c)[0] for c in caps}
    s_min = min(sig.values())
    tag_of = {c: ("d2" if np.isclose(sig[c], s_min) else "x2") for c in caps}
    print(f"--- common dT = {2*s_min*1e3:.1f} ms for every cap: spread phi_max - phi_min "
          f"[km/h] (tags {tag_of}) ---")
    sp, est = {}, {}
    for wi in windows:
        for c in caps:
            t = tag_of[c]
            sp[(wi, c)] = phi(wi, c, "max", t) - phi(wi, c, "min", t)
            s1 = phi(wi, c, "max", "d1") - phi(wi, c, "min", "d1")
            s2 = phi(wi, c, "max", "d2") - phi(wi, c, "min", "d2")
            pw = np.log(s2 / s1) / np.log(2.0)
            est[(wi, c)] = s1 * (2 * s_min / sig[c]) ** pw
    print("   W  " + "  ".join(f"{c:>7g} MJ" for c in caps) + "   8.5 MJ power-law est.")
    for wi in windows:
        print(f"  {wi:2d}  " + "  ".join(f"{sp[(wi, c)]:10.1f}" for c in caps)
              + (f"   {est[(wi, 8.5)]:10.1f}" if 8.5 in caps else ""))
    xs = [d for d in (res.get((w, c, sd, "x2")) for w in windows for c in caps
                      for sd in SIDES) if d is not None]
    x1 = all((not d["failed"]) and d["success"] and
             float(d["budget"]) - float(d["j_reg"]) >= -TOL_BUDGET_S for d in xs)
    print(f"X1 {len(xs)} x2 solves converged and within budget: {pred(x1)}")
    if 8.5 in caps and 4.0 in caps:
        got = sorted(w for w in windows if sp[(w, 4.0)] >= sp[(w, 8.5)])
        core = sorted(set(got) - set(X2_MAYBE))
        print(f"X2 windows with 4 MJ >= 8.5 MJ: {got} (registered {list(X2_SET)}, "
              f"{list(X2_MAYBE)} optional): {pred(core == sorted(X2_SET))}")
        off = [w for w in windows
               if abs(sp[(w, 8.5)] / est[(w, 8.5)] - 1.0) > X3_REL]
        print(f"X3 8.5 MJ spread within +-{X3_REL:.0%} of the power-law estimate; "
              f"outside: {off}: {pred(not off)}")
    make_common_figure(windows, caps, sp, 2 * s_min)


def make_common_figure(windows, caps, sp, d_t):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(11, 4.4))
    wdt = 0.8 / len(caps)
    x = np.arange(len(windows))
    for k, cap in enumerate(caps):
        ax.bar(x + (k - (len(caps) - 1) / 2) * wdt, [sp[(w, cap)] for w in windows],
               wdt, label=f"{cap:g} MJ")
    ax.set_xticks(x)
    ax.set_xticklabels([f"W{w}" for w in windows])
    ax.set_xlabel("hazard window")
    ax.set_ylabel(r"$\varphi_{max} - \varphi_{min}$ [km/h]")
    ax.set_title(f"Output A ({mc.VERSION}, T2, Suzuka Q) at a COMMON budget "
                 f"$\\delta T$ = {d_t*1e3:.1f} ms: recharge-cap comparison")
    ax.grid(alpha=0.3, axis="y")
    ax.legend(fontsize=8)
    fig.tight_layout()
    f = HERE / "envelope_common_dt_engineering.png"
    fig.savefig(f, dpi=130)
    plt.close(fig)
    print(f"figure: {f.name} in scripts/")


def make_summary_figure(windows, caps, spread):
    """Engineering headline of output A: per window, how far apart the peaks of two
    legal laps within 2 sigma of optimal can be, at each recharge cap."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(11, 4.4))
    wdt = 0.8 / len(caps)
    x = np.arange(len(windows))
    for k, cap in enumerate(caps):
        ax.bar(x + (k - (len(caps) - 1) / 2) * wdt, [spread[(w, cap)] for w in windows],
               wdt, label=f"{cap:g} MJ")
    ax.axhline(F4_MAX_KMH, color="k", ls=":", lw=0.8, label=f"F4 short-window bound "
                                                         f"{F4_MAX_KMH:g} km/h")
    ax.set_xticks(x)
    ax.set_xticklabels([f"W{w}" for w in windows])
    ax.set_xlabel("hazard window")
    ax.set_ylabel(r"$\varphi_{max} - \varphi_{min}$ at $\delta T$ = 2$\sigma$ [km/h]")
    ax.set_title(f"Output A ({mc.VERSION}, T2, Suzuka Q): peak-speed spread between two "
                 f"legal near-optimal laps, per window")
    ax.grid(alpha=0.3, axis="y")
    ax.legend(fontsize=8)
    fig.tight_layout()
    f = HERE / "envelope_summary_engineering.png"
    fig.savefig(f, dpi=130)
    plt.close(fig)
    print(f"figure: {f.name} in scripts/")


def make_figures(windows, caps, refs, res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colours = {"max": "tab:red", "min": "tab:blue"}
    for wi in windows:
        figA, axA = plt.subplots(1, len(caps), figsize=(5.8 * len(caps), 4.4),
                                 squeeze=False)
        figB, axB = plt.subplots(1, len(caps), figsize=(5.8 * len(caps), 4.4),
                                 squeeze=False)
        drawn = False
        for ax, bx, cap in zip(axA[0], axB[0], caps):
            ref, start = refs[cap]
            d_any = next((res.get((wi, cap, sd, t)) for sd in SIDES for t in TAGS
                          if res.get((wi, cap, sd, t)) is not None), None)
            if d_any is None:
                continue
            drawn = True
            nodes = np.asarray(d_any["nodes"], int)
            sig = float(d_any["sigma"])
            phi_ref = float(np.max(ref.v[nodes])) * MS_TO_KMH
            ax.plot([0.0], [phi_ref], "ko", label=f"reference ({start})")
            s_w = ref.s[nodes].copy()
            if np.any(np.diff(s_w) < 0):                      # window wraps s = 0
                k = int(np.argmax(np.diff(s_w) < 0)) + 1
                s_w[k:] += ref.s[-1]
            bx.plot(s_w, ref.v[nodes] * MS_TO_KMH, "k-", lw=1.2, label="reference")
            for side in SIDES:
                c = colours[side]
                pts = []
                for tag in TAGS:
                    d = res.get((wi, cap, side, tag))
                    if d is None or d["failed"] or not d["success"]:
                        continue
                    x, y = float(d["delta_t"]) * 1e3, float(d["phi"]) * MS_TO_KMH
                    mk = "s" if tag == "c2" else "o"
                    ax.plot(x, y, mk, color=c, mfc="none" if tag == "c2" else c,
                            label=f"{side} {tag}")
                    slope = float(d["dual"]) * MS_TO_KMH / 1e3 * (1 if side == "max"
                                                                 else -1)
                    dx = 0.25 * sig * 1e3
                    ax.plot([x - dx, x + dx], [y - slope * dx, y + slope * dx], "-",
                            color=c, lw=0.8, alpha=0.7)
                    pts.append((x, y, tag))
                    if tag in ("d2", "c2"):
                        bx.plot(s_w, np.asarray(d["v"])[nodes] * MS_TO_KMH,
                                "-" if tag == "d2" else "--", color=c, lw=1.0,
                                label=f"{side} 2$\\sigma$ {tag}")
                xs = [0.0] + [p[0] for p in pts if p[2] in ("d1", "d2", "d4")]
                ys = [phi_ref] + [p[1] for p in pts if p[2] in ("d1", "d2", "d4")]
                ax.plot(xs, ys, ":", color=c, lw=0.8)
            ax.set_xlabel("lap-time budget $\\delta T$ [ms]")
            ax.set_ylabel("peak speed over the window $\\varphi$ [km/h]")
            ax.set_title(f"W{wi}, {cap:g} MJ: $\\sigma$ = {sig*1e3:.1f} ms")
            ax.grid(alpha=0.3)
            ax.legend(fontsize=7, loc="best")
            bx.set_xlabel("lap distance s [m]")
            bx.set_ylabel("speed [km/h]")
            bx.set_title(f"W{wi}, {cap:g} MJ: v(s) at $\\delta T$ = 2$\\sigma$")
            bx.grid(alpha=0.3)
            bx.legend(fontsize=7, loc="best")
        if not drawn:
            plt.close(figA)
            plt.close(figB)
            continue
        figA.suptitle(f"Envelope (validation): peak vs budget; short lines = budget "
                      f"dual (local slope, envelope theorem) -- {mc.VERSION}")
        figB.suptitle(f"Envelope (engineering): legal near-optimal speed through "
                      f"W{wi} -- {mc.VERSION} T2")
        for fig in (figA, figB):
            fig.tight_layout()
        fa = HERE / f"envelope_W{wi:02d}_validation.png"
        fb = HERE / f"envelope_W{wi:02d}_engineering.png"
        figA.savefig(fa, dpi=130)
        figB.savefig(fb, dpi=130)
        plt.close(figA)
        plt.close(figB)
        print(f"figures: {fa.name}, {fb.name} in scripts/")


def main():
    global OUT
    from stresstest.physics.collocation import MODEL_FORM
    from stresstest.rulebook.loader import load_rulebook
    from plot_gate1_qss import RULE_VERSION
    from collocate_gate1 import energy_rules
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("run", "report"))
    ap.add_argument("--windows", type=int, nargs="+", default=[PILOT_WINDOW],
                    help="window indices (default: the pilot window)")
    ap.add_argument("--force", action="store_true", help="redo existing results")
    ap.add_argument("--caps", type=float, nargs="+", help="subset of the caps")
    ap.add_argument("--sides", nargs="+", choices=SIDES, default=list(SIDES))
    ap.add_argument("--tags", nargs="+", choices=tuple(TAGS), default=list(DEFAULT_TAGS))
    ap.add_argument("--verbose", action="store_true", help="full IPOPT log")
    ap.add_argument("--diag", action="store_true",
                    help="diagnostic re-solve into *_diag.npz (originals untouched)")
    a = ap.parse_args()
    rules = energy_rules(load_rulebook(RULE_VERSION))
    mc.VERSION = rules["version"]
    mc.OUT = mc.results_dir(mc.VERSION)
    OUT = OUT_ROOT / f"{mc.VERSION}-{MODEL_FORM}"
    caps = rules["recharge_caps"]
    for rc in caps:
        if rc not in LIFT_BAND_KMH:
            ap.error(f"no pre-registered A2 band for cap {rc:g} MJ")
    print(f"[{mc.VERSION}] laps: {mc.OUT}\n        envelope: {OUT}  caps {caps} MJ")
    sweep_caps = tuple(caps)
    if a.caps:
        bad = [c for c in a.caps if c not in caps]
        if bad:
            ap.error(f"caps {bad} not in the rulebook sweep {caps}")
        caps = tuple(a.caps)
    if a.mode == "run":
        run(a.windows, caps, a.force, a.sides, a.tags, a.verbose, a.diag, sweep_caps)
    else:
        report(a.windows, caps)


if __name__ == "__main__":
    main()