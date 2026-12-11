"""D-A closing-speed map, v20: H1 on every hazard window, both circuits, both worlds.

Decisions 66-69 (Phase 2). Gate 1 failed (decision 65 criteria; vehicle-dynamics@75dc1e4
has no separate drag / power identification), so D-A runs on the two bracket worlds
(decision 66 (a)). The map is D-A output B, H1 (decision 67 (b)); output A stays the
frozen forecast's L1 / L3 rows on W8 / W6. Rule sets r26, r27 and r27_a5, a5 read as
R27's FIA-F1-DOC-111 bracket (decision 68 (b)). Headline: the S- bound, windows ranked
by it; S0 printed beside it as the no-harvest reference (decision 69 (a)). Windows
whose S- maximum is cut off by the table's lower edge are flagged C, and the S-+ scan
(never cut off) is ranked beside the headline as a disclosure (decision 71 (b)).

Tier T2 (legal bound), qualifying, model car: every number is the same fixed car under
two rule versions, never a team or a driver. No IPOPT: the fast car is a saved lap.

CELLS
  circuit (Suzuka, Monza) x world (fast, slow) x set (r26, r27, r27_a5) x cap (8.5, 4 MJ),
  and in each cell every hazard window of that circuit and world.

FAST CAR (decision 67 (b)). The frozen v20 reference lap of the cell: the start named
by the cell's ladder envelope file (ref_start of the 'max' side, resolved exactly as
post_figures.reference), a full-lap ds-6 optimum. Before use, its SHA-256 must equal
the frozen forecast's input hash (forecast/r27_v20_forecast.json, decision 62), and its
setup stamp must hold the world the pass runs on (stamp_q_d, stamp_mu, stamp_q_l: the
fields setup_stamp records but does not check).

SLOW CARS (hazard/energy_state.py, unchanged since v17; its docstring has the
derivation). Same car, ICE at its fuel-flow ceiling, MGU-K pinned to a legal energy
extreme: S0 (P_dc = 0), S- (max harvest at the C5.2.11 table within the budget
B = min(C5.2.10 cap, C5.2.9 window)), S-+ (S- with crank harvest <= ICE power). Both
cars leave the entry apex at the fast lap's speed there and meet its exit-apex speed.
Quasi-steady point-mass envelope, Heun on v^2 (Milliken & Milliken, Race Car Vehicle
Dynamics, ch. 2), forward and backward:
    forward   d(v^2)/ds =  2 (min(F_drive, F_grip) - F_res) / m
    backward  d(v^2)/ds = -2 (F_grip + F_res) / m          from the exit apex
    F_drive = eta_dt (P_ice,max(v) + P_K,mech) / v,  P_K,mech = 0.97 P_dc (deploy),
              P_dc / 0.97 (harvest)  (C5.2.21, its inverse "where appropriate")
H1 = max over the window of (v_fast - v_slow), v_fast the pass pinned to the fast lap's
own P_k so both cars go through the same integrator (check H1 is that this pass
reproduces the collocation lap). Start-delay scan: the harvest interval's first node
is scanned for the worst H1 (scan_harvest_start).
    S- bound = max(H1 scan S-, H1 scan S-+)               (the headline, decision 69 (a))
A lower bound on the legal worst: one contiguous harvest interval per family, fixed
rate law (disclosed with every number).

WORLDS. Windows (hazard_windows_suzuka.build_windows) use m, mu, q_l^C and the MEASURED
speed, not q_d: Suzuka's two worlds share one window set; Monza's carry mu x1.1 / x0.9,
and at x0.9 the second Roggia apex splits W2 (windows_circuit.py M3). Each world is
built with its own mu; windows are matched across worlds by their apex pair (MATCH_M)
and only matched windows are compared across worlds. The ladder window (Suzuka W8,
Monza W6) must be matched in both worlds.

Cap tables are built up to the circuit's own grid top (world/circuits.py v_grid_hi:
Suzuka 112.1429, Monza 120 m/s), not the 100 m/s default the v19 H1 driver used:
np.interp holds the last table value above the top, so a fast low-drag lap would have
been silently clipped there (the v19 E13 looked only at the lower edge).

CHECKS (PASS / FAIL; correctness, per cell)
  H0  inputs: reference lap hash == frozen; stamp (q_d, mu, q_l) == the world's;
      lap mesh == the ds-6 mesh; ladder window matched in both worlds
  H1  validation: the pinned pass reproduces the fast lap entry apex -> peak,
      max |dv| <= E1_TOL_KMH in every window (v19 E1)
  H2  physics order, greedy: v_S- <= v_S0 everywhere (v19 E2a)
  H3  physics order, unbudgeted: v_S- <= v_S-+ <= v_S0 within the chatter bound (v19 E6)
  H4  scan >= greedy, both families (v19 E9)
  H5  greedy budget not binding -> a* = 0 and scan = greedy (v19 E11)
  H6  every profile behind a reported scan stays >= the table's lower edge (v19 E13)
  H7  NEW: every profile in the cell (fast lap and every pass) stays <= the table's
      upper edge
A cell with any FAIL is printed and saved but marked; report mode ranks only PASS cells.

PREDICTIONS (decision 70 (a); registered before the run, after `plan`, from its
measured window list and fast-lap window peaks only; judged in `report` on cells whose
checks all PASS; a cell with a FAIL is "not judged", never counted as a pass)
  P1  Suzuka, every cell: the three largest S- bounds are on W8, W10 and W14, the
      three long windows (896-1027 m), each leaving a slow corner (hairpin, Spoon,
      chicane) and with the highest fast-car window peak in every cell (>= 9 km/h
      above the next window). So W8 (to Spoon) ranks <= 3: the Gate-2 quantity.
  P3  ladder windows (Suzuka W8, Monza nominal W6), every circuit x world x cap:
      S- bound r27 - r26 > 0. The R27 fast car is faster in the window (L1 raised
      everywhere, smallest +4.7 km/h); the R27 slow car harvests at least as hard
      (C5.2.7 375 vs 350 kW) with at least the same budget (4.5 vs 4 MJ at 8.5).
      Risk named in advance: a different entry-apex speed could offset it.
  P4  ladder windows: sign(S- bound a5 - r27) = sign(fast-lap window peak a5 - r27).
      a5 changes only the deploy taper and no slow car deploys, so only the fast car
      differs. No prediction where the peak gap is below P4_PEAK_RES_KMH (the plan
      shows two such cells, Suzuka slow world).
  P5  Suzuka W8, every cell: 80 <= S- bound <= 250 km/h. A range against a broken
      pipeline (H1 near 0, or near the fast car's whole speed), not a hazard
      estimate (v19, superseded: 150-200).
  No Monza rank is predicted: on the main straight (long, entry ~200+ km/h from
  Parabolica) and W1 (shorter, entry ~107 km/h from the Rettifilo) length and entry
  speed pull H1 in opposite directions, and four Monza window peaks sit within
  1 km/h of each other (fast world, r26, 8.5 MJ).
`run` refuses while PRED is None. A miss prints PREDICTION MISSED and is recorded,
never re-tuned.

OUTPUT (data/, gitignored)
  data/h1_map/<circuit>/<world>/<VERSION>-<MODEL_FORM>/h1_r<cap>.npz   one per cell
FIGURES (generated locally, never committed while the repository is private)
  data/h1_map/h1_map_validation.png   H1 check: max |dv| entry -> peak, every window
                                      and cell, against E1_TOL_KMH
  data/h1_map/h1_map_engineering.png  S- bound per window, r26 vs r27 (a5 bracket
                                      marker), both caps, both worlds, per circuit

SANDBOX RECORD (no OpenF1, no saved laps: stand-in tables and windows)
  tests/test_h1_map_v20.py, 9 tests. Mutations 9: 8 killed; 1 survived and equivalent
  (e2a forced True: v_S- <= v_S0 is a law of the kernel on valid input, so no valid
  input can fail it; the check guards the kernel, not this file). One stand-in cell
  run end to end (window rows, H0-H7, .npz, report, both figures); its H1 FAIL came
  from the stand-in lap (window end nodes overwritten by the next window's entry), as
  the check is meant to catch.
  Plan fix: the ladder window is named by its index in the nominal (mu x1.0) build and
  found in each world by apex pair (ladder_in_worlds, as ladder_w8.w8_window); the first
  plan compared world indices and printed a false H0 FAIL at Monza (fast W6 = slow W7).
  Predictions added: 14 tests; mutations 9 more, 8 killed. Survivor: the run() line
  that turns the matched position into the world's window index (I/O glue, no world
  build in the sandbox); every run cell prints "ladder window W.." so the real run
  shows it (Monza slow must read W7).
  Decision 71: 15 tests; mutations 4 more (censored flag, apex match, split letters,
  host window), all killed. The new report was run in the sandbox on the 24 cells
  rebuilt from the run and plan logs: its 37 prediction lines equal run 1's report
  line for line, and its S-+ ranks equal the ones in the run record.

DECISION 71 (b): FLOOR CENSORING (found in run 1). scan_harvest_start rejects a start
whose slow car falls below the cap tables' lower edge (v_grid[0] = 5 m/s, 18 km/h).
A rejected start would give a larger H1, so where any S- start is rejected the S-
maximum is cut off at the floor: still a lower bound, but ranks and r27 - r26 between
two cut-off maxima are partly set by where the table starts. Only S- (harvest may
exceed the ICE's crank power and brake the car on a straight) is ever rejected; S-+
never is (rej(+) = 0 in all 24 cells). report flags these windows C (rej(-) > 0),
prints the S-+ scan and its rank beside the headline, and names every window as in
the circuit's fast world (Monza mu x0.9: W2a, W2b, and the main straight W7 = W6).
The headline stays the S- bound (decision 69); no prediction is re-judged on S-+.

RUN RECORD, run 1 (data\\h1_map_run.txt, data\\h1_map_report.txt)
  H0-H7 PASS in all 24 cells. Ladder window: Suzuka W8 in both worlds; Monza fast W6,
  slow W7 (the nominal W6, 5090 -> 882 m). H1 max |dv| 2.88 km/h (Monza slow W0, the
  31 m Rettifilo window, r27 8.5 MJ) against E1_TOL_KMH 3.0.
  Predictions (registered before the run; judged on all 24 cells, every one PASS):
    P1  4 / 12 PASS, PREDICTION MISSED in 8: W7 (474 m, into the hairpin) enters the
        top three through S-, well above S-+ (e.g. r27 fast 8.5 MJ 250.2 vs 195.1);
        in 6 of the 8 W7 is floor-censored, in r27 / r27_a5 fast 4 MJ it is not. The
        sentence in P1's text, W8 rank <= 3, held in all 12 (rank 1 in 10, 2 in 2).
    P3  7 / 8 PASS, MISSED Suzuka slow 4 MJ: W8 r27 - r26 = -9.4 km/h, and -8.7 on S-+
        (never censored), so not the floor; cause open (the entry-apex speed named in
        advance is checkable from ds6_r4_pert6 vs ds6_r4_pert2).
    P4  4 / 5 PASS, MISSED Suzuka fast 8.5 MJ: bound gap +0.1 km/h against a peak gap
        of -9.9; the registration set a resolution on the peak gap, not on the bound
        gap (recorded as written). Suzuka fast 4 MJ (gap 0.9) and slow 8.5 / 4 MJ
        (0.2 / 0.0) carried no prediction.
    P5  10 / 12 PASS, MISSED Suzuka slow r27 and r27_a5 8.5 MJ: W8 257.8 km/h, both
        floor-censored (9 rejected starts); the 250 upper limit was too low.
  Floor censoring (C), by window: Suzuka W8 12 / 12 cells (5-9 starts), W7 8, W1 2
  (slow r27 / a5 8.5 MJ); Monza W1 12 / 12 (1-8), slow W0 6, slow W2b 2, slow W5 4.
  S-+ ranking (disclosure, from the run log; report must print the same): Suzuka top
  three W8, W10, W14 in all 12 cells, W8 rank 1 in all 12; Monza W1 rank 1 and the
  main straight rank 4 in all 12, as under the S- bound.
  r27 - r26 on the ladder windows, S- bound | S-+ [km/h]: Suzuka W8 fast 8.5 +1.8 |
  +1.7, fast 4 +6.9 | -8.0, slow 8.5 +15.9 | +1.0, slow 4 -9.4 | -8.7; Monza main
  straight fast 8.5 +26.0 | +24.8 (a5 - r26 +2.2), fast 4 +13.3 | +12.2 (a5 -1.2),
  slow 8.5 +12.8 | +5.7, slow 4 +10.3 | +4.6. On the main straight R27's increase is
  almost all the DOC-111 taper: with a5 it is +2.2 / -1.2 km/h in the fast world.
  Context, not a finding: H1(S0) on Suzuka W8 is 48-65 km/h; any comparison with the
  closing speed reported at Spoon in the 2026 race needs a registered test and a source.

Modes:
  plan    windows per circuit and world, cross-world matching, every reference lap
          resolved and H0-checked, fast-lap peak per window. No integration.
  run     every cell; one .npz per cell; per-window table and H0-H7 per cell
  report  ranks by the S- bound per cell with C flags and the S-+ rank beside it,
          R27 - R26 per window (S- bound, a5 bracket, S-+), predictions, figures

Run (repo root; each needs the local OpenF1 cache):
  .venv\\Scripts\\python scripts\\h1_map_v20.py plan > data\\h1_map_plan.txt 2>&1
  .venv\\Scripts\\python -u scripts\\h1_map_v20.py run > data\\h1_map_run.txt 2>&1
  .venv\\Scripts\\python scripts\\h1_map_v20.py report > data\\h1_map_report.txt 2>&1
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

FORECAST = ROOT / "forecast" / "r27_v20_forecast.json"
OUT_ROOT = ROOT / "data" / "h1_map"
LADDER_WINDOW = {"suzuka": 8, "monza": 6}        # freeze_forecast.LADDER_CTX
CIRCUITS = tuple(LADDER_WINDOW)
WORLDS = ("fast", "slow")
SETS = ("r26", "r27", "r27_a5")                  # decision 68 (b)
CAPS = (8.5, 4.0)                                # freeze_forecast.CAPS
DS = 6.0
E1_TOL_KMH = 3.0                                 # v19 E1, kept
MATCH_M = 3.0                                    # apex-pair match across worlds [m]
STAMP_RTOL = 1e-9
MS_TO_KMH = 3.6
PRED = dict(P1_TOP3_SUZUKA=(8, 10, 14),           # decision 70 (a)
            P3_SIGN=1,
            P4_PEAK_RES_KMH=1.0,
            P5_W8_BAND_KMH=(80.0, 250.0))


def ok(flag):
    return "PASS" if flag else "FAIL"


def pred(flag):
    return "PASS" if flag else "PREDICTION MISSED (recorded)"


# ------------------------------------------------------------------ pure ----
def window_row(vf, pkf, kap, th, h, *, budget_mj, v_valid, v_top, dp_jump, phys):
    """H1 on one window (pure). vf, pkf: fast-lap speed [m/s] and P_k [kW] on the
    window nodes; kap, th: curvature and grade there; h: node spacing [m]; budget_mj:
    S- / S-+ budget B; v_valid / v_top: lower / upper edge of the cap tables [m/s];
    dp_jump: table_power_jump_w; phys: window_pass keyword arguments. Speeds in the
    returned dict are km/h; k_* are node indices inside the window."""
    from stresstest.hazard.energy_state import (closing_speed, scan_harvest_start,
                                                 sliding_chatter_bound, window_pass)
    vf = np.asarray(vf, float)
    v0, vx = vf[0], vf[-1]
    pin = window_pass(v0, kap, th, h, mode="pinned", p_dc_pinned=pkf,
                      harvest_inverse=True, v_exit=vx, **phys)
    s0 = window_pass(v0, kap, th, h, mode="S0", v_exit=vx, **phys)
    sm = window_pass(v0, kap, th, h, mode="S-", budget_mj=budget_mj, v_exit=vx, **phys)
    sp = window_pass(v0, kap, th, h, mode="S-+", budget_mj=budget_mj, v_exit=vx, **phys)
    smi = window_pass(v0, kap, th, h, mode="S-", v_exit=vx, **phys)
    spi = window_pass(v0, kap, th, h, mode="S-+", v_exit=vx, **phys)
    scm, am, hsm, ksm, rjm = scan_harvest_start(
        pin.v, v0, kap, th, h, mode="S-", budget_mj=budget_mj, v_exit=vx,
        v_valid=v_valid, **phys)
    scp, ap, hsp, ksp, rjp = scan_harvest_start(
        pin.v, v0, kap, th, h, mode="S-+", budget_mj=budget_mj, v_exit=vx,
        v_valid=v_valid, **phys)
    kpk = int(np.argmax(vf))
    e1 = float(np.max(np.abs(pin.v[:kpk + 1] - vf[:kpk + 1]))) * MS_TO_KMH
    h0, k0 = closing_speed(pin.v, s0.v)
    hm, _ = closing_speed(pin.v, sm.v)
    hp, _ = closing_speed(pin.v, sp.v)
    e2a = bool(np.all(sm.v <= s0.v + 1e-9))
    d_ord = np.maximum(smi.v - spi.v, spi.v - s0.v)
    tol = sliding_chatter_bound(np.minimum(smi.v, spi.v), h, phys["m"],
                                phys["eta_dt"], dp_jump)
    e6 = bool(np.all(d_ord <= tol))
    gv_m, gv_p = bool(sm.v.min() >= v_valid), bool(sp.v.min() >= v_valid)
    e9 = all((not gv) or (hs >= hg - 1e-9)
             for gv, hs, hg in ((gv_m, hsm, hm), (gv_p, hsp, hp)))
    e11 = all(g.budget_binds or not gv or (a == 0 and abs(hs - hg) < 1e-12)
              for g, gv, a, hs, hg in ((sm, gv_m, am, hsm, hm), (sp, gv_p, ap, hsp, hp)))
    e13 = all(r is None or r.v.min() >= v_valid for r in (scm, scp))
    bound, src, kb = pick_bound([(hsm, "S-", scm, ksm), (hsp, "S-+", scp, ksp)])
    profiles = [vf, pin.v, s0.v, sm.v, sp.v, smi.v, spi.v] + \
        [r.v for r in (scm, scp) if r is not None]
    v_hi = max(float(np.max(p)) for p in profiles)
    return dict(peak_fast=MS_TO_KMH * float(vf.max()), h0=MS_TO_KMH * h0,
                hm=MS_TO_KMH * hm, hp=MS_TO_KMH * hp, hsm=MS_TO_KMH * hsm,
                hsp=MS_TO_KMH * hsp, bound=MS_TO_KMH * bound, src=src, k_bound=int(kb),
                k_h0=int(k0), a_m=int(am), a_p=int(ap), rej_m=int(rjm), rej_p=int(rjp),
                binds_m=bool(sm.budget_binds), binds_p=bool(sp.budget_binds),
                harvest_mj=float(sm.harvest_mj), e1=e1, e2a=e2a, e6=e6, e9=bool(e9),
                e11=bool(e11), e13=bool(e13), v_hi=MS_TO_KMH * v_hi,
                top_ok=bool(v_hi <= v_top + 1e-9),
                fast_harvests=bool(s0.v.max() > pin.v.max() + 1e-9))


def pick_bound(fams):
    """S- bound = the larger scanned H1 of the families with a valid scan (pure).
    fams: [(H1 [m/s], name, SlowCar | None, node)]. Returns (H1, name, node);
    (nan, 'none', 0) if no family has a valid scan."""
    cands = [(hs, nm, k) for hs, nm, r, k in fams if r is not None]
    if not cands:
        return float("nan"), "none", 0
    return max(cands, key=lambda c: c[0])


def cell_checks(rows):
    """H1-H7 over one cell's window rows (pure). H0 is judged on the inputs."""
    return {"H1": all(r["e1"] <= E1_TOL_KMH for r in rows),
            "H2": all(r["e2a"] for r in rows),
            "H3": all(r["e6"] for r in rows),
            "H4": all(r["e9"] for r in rows),
            "H5": all(r["e11"] for r in rows),
            "H6": all(r["e13"] for r in rows),
            "H7": all(r["top_ok"] for r in rows)}


def rank_desc(values):
    """Rank 1 = largest; nan ranked after every number; ties ranked in order of
    appearance (stable). Returns an int array (pure)."""
    v = np.asarray(values, float)
    key = np.where(np.isnan(v), -np.inf, v)
    order = sorted(range(len(v)), key=lambda i: (-key[i], i))
    r = np.empty(len(v), int)
    for rank, i in enumerate(order, start=1):
        r[i] = rank
    return r


def match_windows(a, b, L, tol=MATCH_M):
    """Pairs (i, j) of windows with the same apex pair within tol [m] on a lap of
    length L (cyclic). a, b: sequences of (apex_in, apex_out). Each window is used at
    most once; a window with no partner is left out (pure)."""
    def d(x, y):
        z = abs(x - y) % L
        return min(z, L - z)
    used, pairs = set(), []
    for i, (ai, ao) in enumerate(a):
        for j, (bi, bo) in enumerate(b):
            if j not in used and d(ai, bi) <= tol and d(ao, bo) <= tol:
                pairs.append((i, j))
                used.add(j)
                break
    return pairs


def input_problem(lap, sha, frozen_sha, q_d, mu, q_l, s_lap, s_mesh):
    """Why a reference lap may not be the fast car of this cell, or None (H0, pure).
    lap: the loaded .npz as a dict; sha / frozen_sha: its SHA-256 now / in the frozen
    forecast (None = not a frozen input)."""
    if frozen_sha is None:
        return "not a frozen input"
    if sha != frozen_sha:
        return "hash differs from the frozen forecast"
    for k, want in (("stamp_q_d", q_d), ("stamp_mu", mu), ("stamp_q_l", q_l)):
        if k not in lap:
            return f"no {k} in the setup stamp"
        if not np.isclose(float(lap[k]), want, rtol=STAMP_RTOL, atol=0.0):
            return f"{k} {float(lap[k]):.6g} != world {want:.6g}"
    if len(s_lap) != len(s_mesh) or not np.allclose(s_lap, s_mesh):
        return "lap is not on the ds-6 mesh"
    return None


def censored(d):
    """Floor-censored windows of a saved cell (decision 71): at least one S- start was
    rejected because the slow car fell below the table's lower edge, so the S- maximum
    is cut off there (pure)."""
    return np.asarray(d["rej_m"]) > 0


def names_like(ref, other, L, tol=MATCH_M):
    """Window labels for `other` named after `ref` (pure). A window with the same apex
    pair as ref window k is 'Wk'. One that is not (a split piece) is named after the
    ref window whose stretch [apex_in, apex_out) holds its entry apex, with letters in
    order of appearance (Monza mu x0.9: W2 -> W2a, W2b).
    ref, other: [(index, apex_in, apex_out)]; L: lap length [m] (cyclic)."""
    def d(x, y):
        z = abs(x - y) % L
        return min(z, L - z)

    def holds(x, a, b):
        return (x - a + tol) % L < (b - a) % L

    out, n = [], {}
    for _, ai, ao in other:
        hit = [k for k, ri, ro in ref if d(ai, ri) <= tol and d(ao, ro) <= tol]
        if hit:
            out.append(f"W{hit[0]}")
            continue
        host = [k for k, ri, ro in ref if holds(ai, ri, ro)]
        k = host[0] if host else -1
        out.append(f"W{k}{'abcdefgh'[n.get(k, 0)]}")
        n[k] = n.get(k, 0) + 1
    return out


def _good(d):
    return d is not None and bool(d["checks_ok"])


def _at(d, w):
    """Row position of window index w in a saved cell, or None."""
    hit = np.flatnonzero(np.asarray(d["w"]) == w)
    return int(hit[0]) if hit.size else None


def judge_predictions(cells, p):
    """[(name, cell tag, True / False / None)] for P1, P3, P4, P5 (pure).
    cells: {(circuit, world, set, cap): saved cell dict or None}; None = not judged."""
    out = []
    for (c, w, st, cap), d in cells.items():
        if c != "suzuka":
            continue
        tag = f"{c}/{w} {st} {cap:g} MJ"
        if not _good(d):
            out += [("P1", tag, None), ("P5", tag, None)]
            continue
        top = np.asarray(d["w"])[np.argsort(rank_desc(d["bound"]))[:3]]
        out.append(("P1", tag, set(int(x) for x in top) == set(p["P1_TOP3_SUZUKA"])))
        i = _at(d, LADDER_WINDOW["suzuka"])
        lo, hi = p["P5_W8_BAND_KMH"]
        out.append(("P5", tag, None if i is None else bool(lo <= d["bound"][i] <= hi)))
    for c in CIRCUITS:
        for w in WORLDS:
            for cap in CAPS:
                r26, r27, a5 = (cells.get((c, w, st, cap)) for st in SETS)
                tag = f"{c}/{w} {cap:g} MJ"
                if not (_good(r26) and _good(r27)):
                    out.append(("P3", tag, None))
                else:
                    i, j = _at(r26, int(r26["ladder_w"])), _at(r27, int(r27["ladder_w"]))
                    out.append(("P3", tag, None if i is None or j is None else
                                bool(np.sign(r27["bound"][j] - r26["bound"][i])
                                     == p["P3_SIGN"])))
                if not (_good(r27) and _good(a5)):
                    out.append(("P4", tag, None))
                    continue
                i, j = _at(r27, int(r27["ladder_w"])), _at(a5, int(a5["ladder_w"]))
                if i is None or j is None:
                    out.append(("P4", tag, None))
                    continue
                gap = a5["peak_fast"][j] - r27["peak_fast"][i]
                if abs(gap) < p["P4_PEAK_RES_KMH"]:
                    continue                      # no prediction registered here
                out.append(("P4", tag, bool(np.sign(a5["bound"][j] - r27["bound"][i])
                                            == np.sign(gap))))
    return out


def require_registration(pred_table=None):
    """run refuses until decision 70 has registered the predictions."""
    if (PRED if pred_table is None else pred_table) is None:
        raise SystemExit("PRED is not registered (decision 70): run plan, register the "
                         "predictions in this file, then run")


# ------------------------------------------------------------------- I/O ----
def frozen_files():
    return json.loads(FORECAST.read_text(encoding="utf-8"))["inputs"]["files"]


def rel(f):
    return Path(f).resolve().relative_to(ROOT.resolve()).as_posix()


def world_build(circuit, world):
    """Windows, mesh, car and gears of one circuit and world (no rule set)."""
    from collocate_gate1 import collo_world
    from hazard_windows_suzuka import build_windows
    from plot_gate1_qss import build_gears
    from stresstest.world.circuits import bracket_world, get_circuit
    circ = get_circuit(circuit)
    wld = bracket_world(circ, world)
    b = build_windows(circuit, wld["mu_scale"])
    s_c, kappa_c, theta_c, L = collo_world(b["world"], DS)
    sched, _ = build_gears(b["car"], b["trace"])
    return dict(circ=circ, world=wld["name"], q_d=wld["q_d"], m=b["m"], grip=b["grip"],
                wins=b["wins"], s_c=s_c, kappa_c=kappa_c, theta_c=theta_c, L=L,
                h=float(s_c[1] - s_c[0]), sched=sched)


def set_build(stem, wb):
    """Rule-set part of a cell: cap tables to the circuit's grid top, energy rules."""
    from collocate_gate1 import build_cap_tables, energy_rules
    from stresstest.hazard.energy_state import table_power_jump_w
    from stresstest.physics import powertrain as pt
    from stresstest.physics.eom import C_RR_DEFAULT
    from stresstest.physics.grip import G_STD
    from stresstest.rulebook.loader import load_rulebook
    rb = load_rulebook(stem)
    v_grid, pice, _, _, tq_har = build_cap_tables(rb, wb["sched"],
                                                  v_grid_hi=wb["circ"].v_grid_hi)
    phys = dict(m=wb["m"], mu=wb["grip"].mu, q_l=wb["grip"].q_l, q_d=wb["q_d"],
                c_rr=C_RR_DEFAULT, g=G_STD, eta_dt=pt.ETA_DT_DEFAULT,
                eff_corr=pt.EFF_CORR_C5_2_21, v_grid=v_grid, pice_grid=pice,
                tq_har_grid=tq_har)
    return dict(version=rb.name, rules=energy_rules(rb), phys=phys,
                v_valid=float(v_grid[0]), v_top=float(v_grid[-1]),
                dp_jump=table_power_jump_w(v_grid, pice, tq_har, pt.EFF_CORR_C5_2_21))


def fast_lap(circuit, world, stem, cap, wb, frozen):
    """(file, lap dict, problem) of the cell's frozen reference lap (H0)."""
    from freeze_forecast import sha256_file
    from post_figures import reference
    f, d, _ = reference(circuit, world, LADDER_WINDOW[circuit], stem, cap)
    if d is None:
        return f, None, "reference lap or its envelope file missing"
    r = rel(f)
    prob = input_problem(d, sha256_file(f), frozen.get(r), wb["q_d"], wb["grip"].mu,
                         wb["grip"].q_l, np.asarray(d["s"], float), wb["s_c"])
    return f, d, prob


def cell_dir(circuit, world, version):
    from stresstest.physics.collocation import MODEL_FORM
    return OUT_ROOT / circuit / world / f"{version}-{MODEL_FORM}"


def ladder_in_worlds(nominal, worlds, k, L, tol=MATCH_M):
    """The ladder window in each world (pure). The window is named by its index k in
    the NOMINAL (mu x1.0) build and found in each world's build by its apex pair, as
    ladder_w8.w8_window does (at Monza mu x0.9 the split W2 shifts every later index
    by one). nominal: (apex_in, apex_out) by index; worlds: {world: [(apex_in,
    apex_out), ...]}. Returns {world: list position or None}."""
    ref = nominal[k]
    out = {}
    for w, wins in worlds.items():
        hit = match_windows([ref], wins, L, tol)
        out[w] = hit[0][1] if hit else None
    return out


def ladder_matched(wbs, circuit):
    """H0 part: (cross-world pairs, {world: list position of the ladder window},
    True iff the ladder window is found in both worlds)."""
    from hazard_windows_suzuka import build_windows
    a, b = (wbs[(circuit, w)] for w in WORLDS)
    nom = build_windows() if circuit == "suzuka" else build_windows(circuit, 1.0)
    nominal = {w.index: (w.apex_in, w.apex_out) for w in nom["wins"]}
    pos = ladder_in_worlds(nominal, {w: [(x.apex_in, x.apex_out)
                                        for x in wbs[(circuit, w)]["wins"]]
                                     for w in WORLDS}, LADDER_WINDOW[circuit], a["L"])
    pairs = match_windows([(w.apex_in, w.apex_out) for w in a["wins"]],
                          [(w.apex_in, w.apex_out) for w in b["wins"]], a["L"])
    return pairs, pos, all(p is not None for p in pos.values())


def build_all():
    wbs = {(c, w): world_build(c, w) for c in CIRCUITS for w in WORLDS}
    return wbs


def plan():
    frozen = frozen_files()
    wbs = build_all()
    for c in CIRCUITS:
        pairs, pos, lad = ladder_matched(wbs, c)
        for w in WORLDS:
            wb = wbs[(c, w)]
            print(f"=== {wb['circ'].name}, world {w}: q_d {wb['q_d']:.4f}, mu "
                  f"{wb['grip'].mu:.3f}, q_l^C {wb['grip'].q_l:.3f}, m {wb['m']:g} kg, "
                  f"{len(wb['wins'])} windows, grid top {wb['circ'].v_grid_hi:.4f} m/s ===")
            for x in wb["wins"]:
                print(f"   W{x.index:<2d} {x.apex_in:7.0f} -> {x.apex_out:7.0f} m "
                      f"({x.window_len:5.0f} m){'  wraps' if x.wraps else ''}")
        print(f"   matched across worlds (fast W, slow W): "
              f"{[(wbs[(c, 'fast')]['wins'][i].index, wbs[(c, 'slow')]['wins'][j].index) for i, j in pairs]}")
        names = ", ".join(f"{w} W{wbs[(c, w)]['wins'][p].index}" if p is not None
                          else f"{w} none" for w, p in pos.items())
        print(f"H0 [{c}] ladder window (nominal W{LADDER_WINDOW[c]}) = {names}: {ok(lad)}")
        for w in WORLDS:
            wb = wbs[(c, w)]
            for stem in SETS:
                sb = set_build(stem, wb)
                for cap in CAPS:
                    f, d, prob = fast_lap(c, w, stem, cap, wb, frozen)
                    head = f"   {c}/{w} {stem:7s} {cap:g} MJ"
                    if d is None or prob:
                        print(f"{head}: H0 FAIL ({prob}) {f}")
                        continue
                    v = np.asarray(d["v"], float)
                    pk = " ".join(f"W{x.index}:{MS_TO_KMH * v[x.nodes].max():.1f}"
                                  for x in wb["wins"])
                    top = MS_TO_KMH * v.max()
                    print(f"{head}: H0 PASS {Path(f).name} lap {float(d['lap']):.3f} s, "
                          f"top {top:.1f} km/h (grid top {MS_TO_KMH * sb['v_top']:.1f}); "
                          f"B {min(cap, sb['rules']['soc_window']):g} MJ; peaks {pk}")


def run():
    require_registration()
    frozen = frozen_files()
    wbs = build_all()
    for c in CIRCUITS:
        _, pos, lad = ladder_matched(wbs, c)
        print(f"H0 [{c}] ladder window (nominal W{LADDER_WINDOW[c]}) in both worlds: {ok(lad)}")
        for w in WORLDS:
            wb = wbs[(c, w)]
            for stem in SETS:
                sb = set_build(stem, wb)
                for cap in CAPS:
                    lw = (wb["wins"][pos[w]].index if pos[w] is not None else -1)
                    run_cell(c, w, stem, cap, wb, sb, frozen, lad, lw)


def run_cell(c, w, stem, cap, wb, sb, frozen, lad, ladder_w):
    f, d, prob = fast_lap(c, w, stem, cap, wb, frozen)
    tag = f"{c}/{w} {sb['version']} {cap:g} MJ"
    if d is None or prob:
        print(f"--- {tag}: H0 FAIL ({prob}); cell not run ---")
        return
    budget = min(cap, sb["rules"]["soc_window"])
    v_l, pk_l = np.asarray(d["v"], float), np.asarray(d["p_k"], float)
    print(f"--- {tag}: fast = {Path(f).name} ({float(d['lap']):.3f} s); B {budget:g} MJ; "
          f"ladder window W{ladder_w} ---")
    print("  W  len[m]  fast pk  H1(S0)  S-+ scan  S- scan  S- bound  src  binds  "
          "rej(-/+)  H1 dv  v_hi [km/h]")
    rows = []
    for x in wb["wins"]:
        nd = x.nodes
        r = window_row(v_l[nd], pk_l[nd], wb["kappa_c"][nd], wb["theta_c"][nd], wb["h"],
                       budget_mj=budget, v_valid=sb["v_valid"], v_top=sb["v_top"],
                       dp_jump=sb["dp_jump"], phys=sb["phys"])
        r.update(w=x.index, apex_in=x.apex_in, apex_out=x.apex_out, len=x.window_len,
                 s_bound=float(wb["s_c"][nd[r["k_bound"]]]),
                 s_h0=float(wb["s_c"][nd[r["k_h0"]]]))
        rows.append(r)
        print(f" {x.index:2d} {x.window_len:7.0f} {r['peak_fast']:8.1f} {r['h0']:7.1f} "
              f"{r['hsp']:9.1f} {r['hsm']:8.1f} {r['bound']:9.1f} {r['src']:>4}  "
              f"{str(r['binds_m']):5}  {r['rej_m']:3d}/{r['rej_p']:<3d} {r['e1']:6.2f} "
              f"{r['v_hi']:7.1f}")
    chk = cell_checks(rows)
    chk["H0"] = bool(lad)
    for k in sorted(chk):
        print(f"{k} [{tag}]: {ok(chk[k])}")
    out = cell_dir(c, w, sb["version"])
    out.mkdir(parents=True, exist_ok=True)
    cols = ("w", "apex_in", "apex_out", "len", "peak_fast", "h0", "hm", "hp", "hsm",
            "hsp", "bound", "s_bound", "s_h0", "a_m", "a_p", "rej_m", "rej_p",
            "binds_m", "binds_p", "harvest_mj", "e1", "v_hi")
    from freeze_forecast import sha256_file
    np.savez(out / f"h1_r{cap:g}.npz", **{k: np.array([r[k] for r in rows]) for k in cols},
             src=np.array([r["src"] for r in rows]), ref_file=rel(f),
             ref_sha=sha256_file(f), budget_mj=budget, set=stem, circuit=c, world=w,
             cap=cap, ladder_w=ladder_w, checks_ok=all(chk.values()),
             **{f"check_{k}": v for k, v in chk.items()})


def load_cell(c, w, stem, cap):
    from stresstest.rulebook.loader import load_rulebook
    f = cell_dir(c, w, load_rulebook(stem).name) / f"h1_r{cap:g}.npz"
    return dict(np.load(f, allow_pickle=False)) if f.exists() else None


def report():
    cells = {(c, w, st, cap): load_cell(c, w, st, cap)
             for c in CIRCUITS for w in WORLDS for st in SETS for cap in CAPS}
    missing = [k for k, v in cells.items() if v is None]
    if missing:
        print(f"missing cells: {missing}")
    for (c, w, st, cap), d in cells.items():
        if d is None:
            continue
        good = bool(d["checks_ok"])
        rk = rank_desc(d["bound"])
        order = np.argsort(rk)
        print(f"=== {c}/{w} {st} {cap:g} MJ ({'checks PASS' if good else 'CHECK FAIL: not ranked'}) ===")
        if not good:
            continue
        cen = censored(d)
        rp = rank_desc(d["hsp"])
        nm = fig_names(cells, c, d)
        diff = [f"W{int(k)}={n}" for k, n in zip(d["w"], nm) if n != f"W{int(k)}"]
        if diff:
            print(f"  names as in the {c} fast world: {', '.join(diff)}")
        print(f"  {int(cen.sum())} floor-censored window(s) (C: an S- start rejected below "
              f"the table's lower edge)")
        print("  rank  W  S- bound  C  at s [m]  H1(S0)  S-+ scan  S-+ rank  fast peak")
        for i in order:
            print(f"  {rk[i]:4d} {int(d['w'][i]):2d} {d['bound'][i]:9.1f}  "
                  f"{'C' if cen[i] else ' '} {d['s_bound'][i]:8.0f} {d['h0'][i]:7.1f} "
                  f"{d['hsp'][i]:9.1f} {rp[i]:8d} {d['peak_fast'][i]:10.1f}")
    for c in CIRCUITS:
        for w in WORLDS:
            for cap in CAPS:
                r26, r27, a5 = (cells[(c, w, st, cap)] for st in SETS)
                if r26 is None or r27 is None:
                    continue
                if not (bool(r26["checks_ok"]) and bool(r27["checks_ok"])):
                    print(f"--- {c}/{w} {cap:g} MJ: r27 - r26 not compared (check FAIL) ---")
                    continue
                a5 = a5 if a5 is not None and bool(a5["checks_ok"]) else None
                print(f"--- {c}/{w} {cap:g} MJ: r27 - r26 per window, S- bound (a5 - r26 "
                      f"as R27's bracket) | S-+ scan; C = censored in r26 or r27 [km/h] ---")
                c26, c27 = censored(r26), censored(r27)
                for i, k in enumerate(r26["w"]):
                    a5s = "" if a5 is None else f"  (a5 {a5['bound'][i] - r26['bound'][i]:+.1f})"
                    a5s += (f"  | S-+ {r27['hsp'][i] - r26['hsp'][i]:+7.1f}"
                            f"  {'C' if c26[i] or c27[i] else ''}")
                    print(f"   W{int(k):<2d} {r27['bound'][i] - r26['bound'][i]:+7.1f}{a5s}")
    if PRED is None:
        print("predictions: not registered (decision 70)")
    else:
        for name, tag, flag in judge_predictions(cells, PRED):
            print(f"{name} [{tag}]: " + ("not judged (check FAIL or missing)"
                                         if flag is None else pred(flag)))
    make_figures(cells)


LABEL_L = 1.0e6     # label-only lap length: no split piece lies in a wrapping window (plan)


def fig_names(cells, c, d):
    """Window names in the figure: as in the circuit's fast world (decision 71 fix:
    at Monza the slow world's W7 is the fast world's W6)."""
    ref = next((cells[(c, "fast", st, cap)] for st in SETS for cap in CAPS
                if cells.get((c, "fast", st, cap)) is not None), None)
    if ref is None:
        return [f"W{int(v)}" for v in d["w"]]
    trip = lambda x: list(zip(np.asarray(x["w"], int), x["apex_in"], x["apex_out"]))  # noqa: E731
    return names_like(trip(ref), trip(d), LABEL_L)


def make_figures(cells):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    tag = "v20 · T2 legal bound · qualifying · model car"
    fig, axes = plt.subplots(len(CIRCUITS), len(WORLDS), figsize=(12, 7), squeeze=False)
    for i, c in enumerate(CIRCUITS):
        for j, w in enumerate(WORLDS):
            ax = axes[i][j]
            for st, mk in zip(SETS, ("o", "s", "^")):
                for cap in CAPS:
                    d = cells[(c, w, st, cap)]
                    if d is not None:
                        ax.plot(d["w"], d["e1"], mk, ms=4, alpha=0.7,
                                label=f"{st} {cap:g} MJ")
            ax.axhline(E1_TOL_KMH, color="k", lw=0.8, ls="--")
            ax.set_title(f"{c} / {w}: pinned pass vs fast lap")
            ax.set_xlabel("window")
            ax.set_ylabel("max |dv| entry -> peak [km/h]")
    axes[0][0].legend(fontsize=7, ncol=2)
    fig.text(0.99, 0.01, tag, ha="right", va="bottom", fontsize=7, color="0.45")
    fig.tight_layout()
    fig.savefig(OUT_ROOT / "h1_map_validation.png", dpi=150)
    plt.close(fig)
    fig, axes = plt.subplots(len(CIRCUITS), len(WORLDS), figsize=(13, 8), squeeze=False)
    for i, c in enumerate(CIRCUITS):
        for j, w in enumerate(WORLDS):
            ax = axes[i][j]
            for k, cap in enumerate(CAPS):
                r26, r27, a5 = (cells[(c, w, st, cap)] for st in SETS)
                if r26 is None or r27 is None:
                    continue
                x = np.arange(len(r26["w"])) + (k - 0.5) * 0.4
                ax.bar(x - 0.1, r26["bound"], 0.2, label=f"R26 {cap:g} MJ")
                ax.bar(x + 0.1, r27["bound"], 0.2, label=f"R27 {cap:g} MJ")
                for dx, d in ((-0.1, r26), (0.1, r27)):
                    for xi, yi, ci in zip(x + dx, d["bound"], censored(d)):
                        if ci:
                            ax.text(xi, yi + 2, "c", ha="center", va="bottom", fontsize=6)
                if a5 is not None:
                    ax.plot(x + 0.1, a5["bound"], "k_", ms=8)
                ax.set_xticks(np.arange(len(r26["w"])))
                ax.set_xticklabels(fig_names(cells, c, r26))
            ax.set_title(f"{c} / {w}: S- bound per window (a5: black dash; c: floor-censored)")
            ax.set_ylabel("closing speed [km/h]")
    axes[0][0].legend(fontsize=7, ncol=2)
    fig.text(0.99, 0.01, tag, ha="right", va="bottom", fontsize=7, color="0.45")
    fig.tight_layout()
    fig.savefig(OUT_ROOT / "h1_map_engineering.png", dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("plan", "run", "report"))
    a = ap.parse_args()
    {"plan": plan, "run": run, "report": report}[a.mode]()


if __name__ == "__main__":
    main()