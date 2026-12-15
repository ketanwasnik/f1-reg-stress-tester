"""D-C step 3: solve the knob points (decisions 87-99) and check them.

Tier T2 (legal bound), qualifying, model car, R26 Issue 21 base; every result tagged
circuit + world. Points, skip rules and reuse come from dc_points (one source of truth);
this module only solves the SOLVE points and checks what is on disk.

SOLVE PROTOCOL. The ladder_w8 reference protocol
unchanged: mesh_convergence.solve_one at ds = 6 m, each point warm-started from its own
three-pass (mesh_convergence.setup of that rule set), never from an R26 lap; K = 3
(base, pert, pert1) with escalation to K = 8 when fewer than 3 succeed or the best two
differ by > 5 ms (ladder_w8.starts_used); K = 8 forced in the FORCE_K8 worlds (both slow
worlds). A failed start is recorded and not retried. The grid check
runs after every solve (mesh_convergence.check_grid): a breach stops the run.
Run order: C5.2.10, C5.2.7, C5.2.8, C5.2.9; within a knob nearest the
anchor first; context points (upward) last.
STOP RULE: a downward point with every required start
attempted and none solved (ALL FAILED) stops that knob's lower points in that world;
they are listed as STOPPED, never skipped past. Context points are outside the rule.
TERMINALS (decision 99 (a)): split by circuit-world, no two drivers on one cell.
  A: suzuka:slow monza:fast     B: monza:slow suzuka:fast
Every point writes its own folder / cap (mesh_convergence.results_dir of its rule
version); the C5.2.10 points share the r26 folder with the anchor at their own caps.
No other driver may run on these cells meanwhile.

CHECK M (monotonicity; registered before the run, a check, not a prediction). Each
downward point TIGHTENS the anchor's feasible set (lower R, P7 or v0; lower W lowers
the box top and the start energy together, and any lap feasible at W is feasible at
4 MJ with E shifted up by 4 - W). So the GLOBAL optimum lap time cannot fall:
  M-down  best-of lap >= anchor best-of lap - DT_S     (downward points)
  M-up    best-of lap <= anchor best-of lap + DT_S     (context points, loosened set)
DT_S = 24.9 ms, the declared Delta-T (decision 35), the decision 90 NOT RANKED
threshold. A FAIL means a multi-start missed the basin at the anchor or at the point;
recorded, never tuned away. SKIP points carry the anchor lap (M trivially PASS).
PREDICTION P-D1 (registered before the run): no point ends ALL FAILED (the ladder and
the cap checks solved every R26-family set at ds 6 with at least one start).

RUN 1 RECORD (terminals A and B; data\\dc_check_A.txt, data\\dc_check_B.txt). All 40
points closed: 36 REUSE, 4 SKIP (Suzuka slow v0 345 / 335, Monza fast 7 MJ, as planned).
Check M: 0 FAIL of 40. P-D1: PASS (no ALL FAILED; each per-terminal check printed
"so far" as it saw 20 points). Solves took 20-46 min each (above the 12-30 estimate).
Lap change vs the r26 8.5 MJ anchor [ms], downward points then context:
               C5.2.10 7/5    C5.2.7 325/300/375   C5.2.8 345/335   C5.2.9 3.5/3.0/4.5
  suzuka fast  +428 / +1199   +211 / +451 / -173   +55 / +166       +190 / +388 / -154
  suzuka slow  +533 / +1455   +159 / +392 / -97    skip / skip      +321 / +492 / -183
  monza fast   skip / +396    +275 / +522 / -318   +265 / +614      +150 / +372 / -228
  monza slow   +328 / +1303   +194 / +549 / -183   +26.0 / +13.6    +249 / +579 / -358
Monza slow v0 335 (+13.6 ms) is inside DT_S (NOT RANKED under decision 90) and 12 ms
faster than v0 345, inside DT_S (M judges each point against the anchor only).

Modes:
  plan  --cells ...   dc_points' table for those cells only
  run   --cells ...   solve every SOLVE point of those cells, in run order
  check [--cells ...] per point: status, best-of lap, Delta lap vs the anchor, M; P-D1
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import dc_points as dp  # noqa: E402

DS = 6.0
DT_S = 0.0249                                     # declared Delta-T (decision 35)
TERMINALS = {"A": (("suzuka", "slow"), ("monza", "fast")),
             "B": (("monza", "slow"), ("suzuka", "fast"))}


# ----------------------------------------------------------------- kernels ------
def run_order(points=dp.POINTS):
    """Decision 94: knob order, nearest the anchor first, context points last."""
    def key(p):
        return (dp.KNOB_ORDER.index(p.knob), p.context, -p.value if not p.context
                else p.value)
    return sorted(points, key=key)


def stopped(knob_states):
    """Decision 94 stop rule. knob_states: [(point, status)] of one knob in run order.
    Returns the set of downward points below the first ALL FAILED downward point."""
    out, hit = set(), False
    for p, st in knob_states:
        if p.context:
            continue
        if hit:
            out.add(p)
        elif st == "ALL FAILED":
            hit = True
    return out


def check_m(point, lap, anchor_lap, dt=DT_S):
    """Check M for one point: True / False, None if either lap is missing."""
    if lap is None or anchor_lap is None:
        return None
    if point.context:
        return bool(lap <= anchor_lap + dt)
    return bool(lap >= anchor_lap - dt)


def parse_cells(tokens):
    cells = []
    for t in tokens:
        c, _, w = t.partition(":")
        if c not in dp.CIRCUITS or w not in dp.WORLDS:
            raise ValueError(f"cell {t!r}: expected <{'|'.join(dp.CIRCUITS)}>:"
                             f"<{'|'.join(dp.WORLDS)}>")
        cells.append((c, w))
    if len(set(cells)) != len(cells):
        raise ValueError("a cell is listed twice")
    return cells


# ----------------------------------------------------------------- driver -------
def anchor_of(circuit, world):
    """(summary dict or None, best lap time or None) of the r26 8.5 MJ anchor."""
    dp._set(circuit, world)
    rk, _, miss = dp.point_state(dp.ANCHOR_SET, dp.ANCHOR_CAP)
    if not rk or miss:
        return None, None
    d = rk[0][1]
    return (dict(start=rk[0][0], harvest=float(d["harvest"]),
                 vmax=float(np.max(d["v"])) * 3.6), float(d["lap"]))


def cell_states(circuit, world, p7, cell_kph, q):
    """[(point, status, ranked, missing, skip reason)] in run order, stop rule applied."""
    from h1_map_v20 import STAMP_RTOL
    anchor, _ = anchor_of(circuit, world)
    rows = []
    for p in run_order():
        sk = dp.skip_reason(p, anchor, p7, cell_kph)
        rk, _, miss = dp.point_state(p.stem, p.cap)
        wp = dp.world_problem(rk[0][1], *q, STAMP_RTOL) if rk and not miss else None
        rows.append([p, dp.status(miss, len(rk), wp, sk), rk, miss, sk])
    for knob in dp.KNOB_ORDER:
        stop = stopped([(r[0], r[1]) for r in rows if r[0].knob == knob])
        for r in rows:
            if r[0] in stop and r[1] == "SOLVE":
                r[1] = "STOPPED"
    return rows


def run(cells):
    import mesh_convergence as mc
    p7, cell = dp.anchor_p7(), dp.cell_kph()
    for c, w in cells:
        q = dp.world_values(c, w)
        anchor, _ = anchor_of(c, w)
        if anchor is None:
            print(f"=== {c} {w}: anchor r26 8.5 MJ missing: no point solved "
                  f"(skip rules unjudgeable)", flush=True)
            continue
        print(f"=== D-C run {c} {w} (R26 Issue 21, T2 model car) ===", flush=True)
        while True:
            rows = cell_states(c, w, p7, cell, q)
            todo = next((r for r in rows if r[1] == "SOLVE"), None)
            if todo is None:
                break
            p, _, _, miss, _ = todo
            dp._set(c, w)
            import flatout_index as fi
            mc.OUT = fi.ref_dir(p.stem)
            mc.OUT.mkdir(parents=True, exist_ok=True)
            ctx = mc.setup(p.stem, c, w)
            print(f"--- {p.knob} {p.value:g} [{ctx['version']}] R {p.cap:g} MJ: soc "
                  f"{ctx['soc']:g} MJ, ers {ctx['ers']:g} kW; starts {miss}", flush=True)
            for k in miss:
                mc.solve_one(ctx, DS, p.cap, k)
        for p, st, rk, miss, sk in rows:
            print(f"  {p.knob:7s} {p.value:6g}: {st}"
                  + (f" ({sk})" if sk else ""), flush=True)


def check(cells):
    p7, cell = dp.anchor_p7(), dp.cell_kph()
    n_fail, n_seen, m_bad = 0, 0, 0
    for c, w in cells:
        q = dp.world_values(c, w)
        _, a_lap = anchor_of(c, w)
        print(f"=== D-C check {c} {w}: anchor r26 8.5 MJ "
              + ("missing" if a_lap is None else f"{a_lap:.3f} s") + " ===")
        for p, st, rk, miss, sk in cell_states(c, w, p7, cell, q):
            lap = a_lap if st == "SKIP" else (float(rk[0][1]["lap"])
                                              if st == "REUSE" else None)
            m = check_m(p, lap, a_lap)
            n_seen += st in ("REUSE", "SKIP", "ALL FAILED")
            n_fail += st == "ALL FAILED"
            m_bad += m is False
            dl = "" if lap is None or a_lap is None else f", d lap {1e3*(lap-a_lap):+.1f} ms"
            best = f" best '{rk[0][0]}'" if st == "REUSE" else ""
            print(f"  {p.knob:7s} {p.value:6g} {'ctx' if p.context else '   '} {st}{best}"
                  f"{'' if lap is None else f' {lap:.3f} s'}{dl}; M "
                  f"{'NOT JUDGED' if m is None else ('PASS' if m else 'FAIL')}")
    print(f"Check M: {m_bad} FAIL")
    print("Prediction P-D1 (no ALL FAILED): " + (
        "PREDICTION MISSED" if n_fail else "PASS (so far)" if n_seen < 40 else "PASS"))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("mode", choices=("plan", "run", "check"))
    ap.add_argument("--cells", nargs="+", default=None,
                    help="circuit:world tokens, or terminal A / B")
    a = ap.parse_args()
    toks = a.cells or [f"{c}:{w}" for c in dp.CIRCUITS for w in dp.WORLDS]
    if len(toks) == 1 and toks[0] in TERMINALS:
        toks = [f"{c}:{w}" for c, w in TERMINALS[toks[0]]]
    cells = parse_cells(toks)
    if a.mode == "run" and a.cells is None:
        raise SystemExit("run needs --cells (one terminal's cells; decision 99)")
    if a.mode == "plan":
        for c, w in cells:
            _plan_cell(c, w)
    elif a.mode == "run":
        run(cells)
    else:
        check(cells)


def _plan_cell(c, w):
    p7, cell = dp.anchor_p7(), dp.cell_kph()
    q = dp.world_values(c, w)
    rows = cell_states(c, w, p7, cell, q)
    n = sum(len(r[3]) for r in rows if r[1] == "SOLVE")
    print(f"=== D-C plan {c} {w} ===")
    for p, st, rk, miss, sk in rows:
        print(f"  {p.knob:7s} {p.value:6g}: {st}"
              + (f" ({sk})" if sk else f" ({len(miss)} starts)" if st == "SOLVE" else ""))
    print(f"  solves listed now: {n}")


if __name__ == "__main__":
    main()