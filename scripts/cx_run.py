"""Crossover sweep, solves: references and free laps in the lambda worlds.

Tier T2 (legal bound), qualifying, model car, 8.5 MJ; every result tagged circuit +
lambda world. Metrics read later by the report step: Suzuka L2 (whole-lap v_max,
r27 - r26, references only) and Monza D2 (dT_EM r27 - r26, dT_EM = T_ref - T_free).

SOLVE PROTOCOL. mesh_convergence.solve_one at ds = 6 m, each set warm-started from its
own three-pass; a failed start is recorded and not retried; the grid check runs after
every solve. Per lambda world, in this order:
  1. r26 reference, K = 8 (the probe).
  2. probe verdict: PASS iff all 8 starts were attempted, at least 2 solved, and the
     solved laps span <= ladder_w8.ESC_GAP_S (5 ms).
  3. r27 reference: K = 3 + the ladder escalation (ladder_w8.starts_used) if the probe
     passed, else K = 8.
  4. Monza only: r26 free lap (W = R = 40 MJ) with the flatout_index fallback: K = 3
     once, and only if all three fail the three warm starts (wref, wpert, wpert1) from
     this world's r26 best-of-8 reference, E shifted to W_RELAX; then the r27 free lap,
     K = 3 + escalation.
STOP RULE. Within a cell, the first item that ends ALL FAILED (or WORLD MISMATCH)
stops every later item of that cell (STOPPED): its metric is NOT JUDGED there. Other
cells go on. Nothing is retried.
RUN ORDER. The middle lambda first at both circuits; then, per circuit, the remaining
lambda nearest the straight-line crossing of its metric's frozen endpoints (Suzuka L2
-1.767 -> +10.562 km/h: 0.143, so lam25; Monza D2 -1.331 -> +0.387 s: 0.775, so lam75);
then the rest. Suzuka first in each phase (references only, first result sooner).
One terminal only.

PREDICTIONS (registered before the run; PASS / PREDICTION MISSED, recorded).
Judged by `check`:
  PX0  no reference ends ALL FAILED. Basis: every r26 / r27 8.5 MJ endpoint reference
       solved with at least one start at both circuits.
  PK1  the probe FAILS at lam25 at both circuits. Basis: both slow worlds hold basins
       27-85 ms apart that the 5 ms gate cannot see.
  PK2  the probe PASSES at lam75 at both circuits. Basis: both fast worlds have one
       optimum (best-of-8 range <= 3 ms).
       lam50: no prediction (no basis).
  PT   every best-of reference lap lies within [fast-end lap - DT_S, slow-end lap +
       DT_S] of its set (frozen data/ladder lap_ms; DT_S = 24.9 ms). Basis: q_d falls
       and mu rises monotonically along the line, and every QSS lap of the grid
       pre-flight moved monotonically with lambda.
Judged by the report step (straight line between the frozen endpoints):
  PL2  Suzuka L2 > +RES_PHI (0.6 km/h) at lam25, lam50, lam75 (line: +1.32, +4.40,
       +7.48). Counter-hint, recorded: in the pre-flight QSS (no energy limit) r26
       leads r27 at lam25 and lam50.
  PD2  Monza D2 < -RES_T (35.2 ms) at lam25 and lam50 (line: -0.902, -0.472 s); at lam75
       not resolved positive, D2 <= +RES_T (line: -0.042 s, about 1.2 RES_T).

RUN RECORD (run 1; data\\cx_plan.txt, data\\cx_run_log.txt, data\\cx_check.txt).
Plan: 6 cells in the registered order, 48 solves listed, no WORLD MISMATCH.
All 6 cells DONE (24 items); no Monza r26 free lap
needed the warm starts (the K = 3 protocol solved at every lambda; at the endpoints
it failed only in the fast world). Best-of laps [s], ref r26 / ref r27 / free r26 /
free r27, probe range [ms]:
  suzuka lam50  92.698 / 92.319                      probe FAIL 11.8
  monza  lam50  77.761 / 77.051 / 75.443 / 75.071    probe PASS  3.1
  suzuka lam25  93.986 / 93.512                      probe FAIL 173.8
  monza  lam75  75.712 / 74.837 / 73.882 / 72.975    probe FAIL 50.0
  suzuka lam75  91.440 / 91.148                      probe FAIL 13.1
  monza  lam25  79.988 / 79.219 / 77.111 / 77.205    probe PASS  2.9
Every reference lap falls monotonically with lambda at both circuits.
  PX0  PASS.
  PK1  PREDICTION MISSED: lam25 FAILS at Suzuka (173.8) but PASSES at Monza (2.9).
  PK2  PREDICTION MISSED: lam75 FAILS at both (Suzuka 13.1, Monza 50.0).
  PT   PASS (12/12).
multi-basin structure is not monotone along the line. 
Suzuka: basins at every interior lambda, one optimum only at the fast end. Monza: one
optimum at lam25 and lam50, basins 50 ms apart at lam75, one optimum at the fast end.
The basis of PK1 / PK2 (basins fade from slow to fast) was wrong. The probe did its
job: r27 ran K = 8 in the 4 FAIL cells. Disclosed with every lambda number: at
Monza lam75 the basin spread (50 ms) exceeds RES_T, so a best-of-8 reference there
is a best-of-8, not a certified optimum.

Modes:
  plan               order and per-cell state from the files (no solve)
  run   [--cells]    solve in run order; --cells circuit:lamNN ... restricts
  check [--cells]    per item: state, best lap, probe; PX0, PK1, PK2, PT
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

FORECAST_JSON = HERE.parent / "forecast" / "r27_v20_forecast.json"
CAP = 8.5
SETS = ("r26", "r27")
PROBE_SET = "r26"
METRIC = {"suzuka": "L2", "monza": "D2"}
FREE_METRICS = ("D2",)
CIRCUIT_ORDER = ("suzuka", "monza")
PK1_WORLD, PK2_WORLD = "lam25", "lam75"


# ----------------------------------------------------------------- kernels ------
def frozen(path=FORECAST_JSON, cap=CAP):
    """({(metric, circuit): (slow, fast)}, {(circuit, world, set): lap_s}) at cap."""
    d = json.loads(Path(path).read_text())
    rows = {(r["id"], r["circuit"]): (float(r["values"]["slow"]), float(r["values"]["fast"]))
            for r in d["rows"] if r.get("id") in ("L2", "D2") and float(r["cap"]) == cap}
    laps = {}
    for cw, v in d["data"]["ladder"].items():
        c, _, w = cw.partition("/")
        for st in SETS:
            k = f"{st}|{cap:g}"
            if k in v.get("lap_ms", {}):
                laps[(c, w, st)] = float(v["lap_ms"][k]) / 1e3
    return rows, laps


def line_crossing(slow, fast):
    """lambda where the straight line slow (0) -> fast (1) crosses zero; None if both
    ends have the same sign."""
    if slow == 0.0:
        return 0.0
    if np.sign(slow) == np.sign(fast):
        return None
    return float(slow / (slow - fast))


def cell_order(lambdas, crossings, circuits=CIRCUIT_ORDER):
    """Run order: middle lambda at each circuit; then per circuit the remaining lambda
    nearest its crossing (lowest lambda if none); then the rest, circuit by circuit.
    lambdas {name: value}; crossings {circuit: lambda* or None}."""
    names = sorted(lambdas, key=lambdas.get)
    mid = min(names, key=lambda n: abs(lambdas[n] - 0.5))
    out = [(c, mid) for c in circuits]
    for c in circuits:
        rest = [n for n in names if (c, n) not in out]
        x = crossings.get(c)
        nxt = rest[0] if x is None else min(rest, key=lambda n: abs(lambdas[n] - x))
        out.append((c, nxt))
    for c in circuits:
        for n in names:
            if (c, n) not in out:
                out.append((c, n))
    return out


def probe_verdict(laps, k8):
    """laps {start: lap_s, or None for a failed start} of the r26 reference.
    (verdict, range_s): None until all K = 8 are attempted; False with fewer than 2
    solved; else range <= ESC_GAP_S."""
    from ladder_w8 import ESC_GAP_S
    if not all(k in laps for k in k8):
        return None, None
    good = [laps[k] for k in k8 if laps[k] is not None]
    if len(good) < 2:
        return False, None
    rng = max(good) - min(good)
    return bool(rng <= ESC_GAP_S), float(rng)


def item_need(kind, stem, circuit, laps, probe):
    """Starts required for one item, given its files and the probe verdict.
    Returns None when the probe is not judged yet (r27 reference waits)."""
    import flatout_index as fi
    from ladder_w8 import STARTS_K3, STARTS_K8, starts_used
    attempted = set(laps)
    good = {k: v for k, v in laps.items() if v is not None}
    if kind == "ref":
        if stem == PROBE_SET:
            return STARTS_K8
        if probe is None:
            return None
        return STARTS_K8 if not probe else starts_used(good, attempted)[0]
    if stem in fi.WARM_SETS.get(circuit, ()):
        proto_failed = all(k in attempted for k in STARTS_K3) and not any(
            k in good for k in STARTS_K3)
        return fi.WARM_STARTS if proto_failed else STARTS_K3
    return starts_used(good, attempted)[0]


def items_of(circuit):
    it = [("ref", st) for st in SETS]
    if METRIC[circuit] in FREE_METRICS:
        it += [("free", st) for st in SETS]
    return it


def cell_state(circuit, files, mismatch=()):
    """[(kind, stem, state, need, pending, best)] in solve order, stop rule applied.
    files {(kind, stem): {start: lap_s or None}}; mismatch: items holding a lap whose
    stamp is not this world. States: DONE, TODO, WAIT, ALL FAILED, WORLD MISMATCH,
    STOPPED. Also returns the probe (verdict, range)."""
    from ladder_w8 import STARTS_K8
    probe = probe_verdict(files.get(("ref", PROBE_SET), {}), STARTS_K8)
    rows, stop, blocked = [], False, False
    for kind, stem in items_of(circuit):
        laps = files.get((kind, stem), {})
        need = item_need(kind, stem, circuit, laps, probe[0])
        if stop:
            rows.append((kind, stem, "STOPPED", need, (), None))
            continue
        if (kind, stem) in mismatch:
            rows.append((kind, stem, "WORLD MISMATCH", need, (), None))
            stop = True
            continue
        if need is None or blocked:
            rows.append((kind, stem, "WAIT", need, (), None))
            blocked = True
            continue
        pend = tuple(k for k in need if k not in laps)
        good = {k: laps[k] for k in need if laps.get(k) is not None}
        best = min(good.items(), key=lambda kv: kv[1]) if good else None
        if pend:
            rows.append((kind, stem, "TODO", need, pend, best))
            blocked = True
        elif best is None:
            rows.append((kind, stem, "ALL FAILED", need, (), None))
            stop = True
        else:
            rows.append((kind, stem, "DONE", need, (), best))
    return rows, probe


def pt_ok(lap, fast_lap, slow_lap, dt):
    """PT for one best-of lap: within [fast - dt, slow + dt]; None if any is missing."""
    if lap is None or fast_lap is None or slow_lap is None:
        return None
    return bool(fast_lap - dt <= lap <= slow_lap + dt)


def judge(cells):
    """cells {(circuit, world): (rows, probe)}. Returns {PX0, PK1, PK2}: True / False /
    None (not judged yet)."""
    refs = [r for rows, _ in cells.values() for r in rows if r[0] == "ref"]
    px0 = (False if any(r[2] == "ALL FAILED" for r in refs)
           else (True if refs and all(r[2] == "DONE" for r in refs) else None))

    def pk(world, want):
        v = [cells[k][1][0] for k in cells if k[1] == world]
        if not v or any(x is None for x in v):
            return None
        return all(x is want for x in v)
    return dict(PX0=px0, PK1=pk(PK1_WORLD, False), PK2=pk(PK2_WORLD, True))


def parse_cells(tokens, order):
    cells = []
    for t in tokens:
        c, _, w = t.partition(":")
        if (c, w) not in order:
            raise ValueError(f"cell {t!r}: expected one of "
                             f"{', '.join(f'{a}:{b}' for a, b in order)}")
        cells.append((c, w))
    if len(set(cells)) != len(cells):
        raise ValueError("a cell is listed twice")
    return [k for k in order if k in cells]


# --------------------------------------------------------------------- io -------
def _set(circuit, world):
    import flatout_index as fi
    import ladder_w8 as lw
    fi.CIRCUIT, fi.WORLD = circuit, world
    lw.CIRCUIT, lw.WORLD = circuit, world
    return fi


def folder_cap(kind, stem):
    import flatout_index as fi
    return (fi.ref_dir(stem), CAP) if kind == "ref" else (fi.free_dir(stem), fi.R_RELAX)


def read_cell(circuit, world, q):
    """files and mismatch for cell_state, read from disk (the world must be set)."""
    import flatout_index as fi
    from dc_points import world_problem
    from h1_map_v20 import STAMP_RTOL
    from ladder_w8 import STARTS_K8
    _set(circuit, world)
    files, mismatch = {}, set()
    for kind, stem in items_of(circuit):
        folder, cap = folder_cap(kind, stem)
        laps = {}
        for k in STARTS_K8 + tuple(fi.WARM_STARTS):
            d = fi._load(fi.lap_file(folder, cap, k))
            if d is None:
                continue
            if fi.lap_ok(d):
                if world_problem(d, *q, STAMP_RTOL) is not None:
                    mismatch.add((kind, stem))
                laps[k] = float(d["lap"])
            else:
                laps[k] = None
        files[(kind, stem)] = laps
    return files, mismatch


def warm_source(circuit, world, best_start):
    """This world's r26 best-of-8 reference, E shifted so E(0) = W_RELAX."""
    import flatout_index as fi
    _set(circuit, world)
    folder, cap = folder_cap("ref", PROBE_SET)
    d = dict(fi._load(fi.lap_file(folder, cap, best_start)))
    d["E"] = np.asarray(d["E"], float) + (fi.W_RELAX - float(d["E"][0]))
    return d, dict(warm_from_cap=CAP, warm_from_start=best_start,
                   warm_from_lap=float(d["lap"]))


def order_now():
    from stresstest.world.circuits import LAMBDAS
    rows, _ = frozen()
    xs = {c: line_crossing(*rows[(METRIC[c], c)]) for c in CIRCUIT_ORDER}
    return cell_order(LAMBDAS, xs)


def fmt_best(best):
    return "" if best is None else f" best '{best[0]}' {best[1]:.3f} s"


def show_cell(c, w, rows, probe):
    pv, pr = probe
    ptxt = ("not judged" if pv is None else ("PASS" if pv else "FAIL")
            + ("" if pr is None else f", range {1e3 * pr:.1f} ms"))
    print(f"=== {c} {w} ({METRIC[c]}): probe {ptxt} ===")
    for kind, stem, st, need, pend, best in rows:
        extra = f" ({len(pend)} of {len(need)} starts to go)" if st == "TODO" else ""
        print(f"  {kind:4s} {stem}: {st}{extra}{fmt_best(best)}")


def run(cells):
    import mesh_convergence as mc
    from dc_points import world_values
    for c, w in cells:
        q = world_values(c, w)
        print(f"=== crossover run {c} {w} (T2 model car, {CAP:g} MJ) ===", flush=True)
        while True:
            files, mm = read_cell(c, w, q)
            rows, probe = cell_state(c, files, mm)
            todo = next((r for r in rows if r[2] == "TODO"), None)
            if todo is None:
                break
            kind, stem, _, need, pend, _ = todo
            fi = _set(c, w)
            folder, cap = folder_cap(kind, stem)
            mc.OUT = folder
            mc.OUT.mkdir(parents=True, exist_ok=True)
            ctx = mc.setup(stem, c, w)
            warm = kind == "free" and tuple(need) == tuple(fi.WARM_STARTS)
            if kind == "free":
                ctx = dict(ctx, soc=fi.W_RELAX)
            src = meta = None
            if warm:
                ref = next(r for r in rows if r[:2] == ("ref", PROBE_SET))
                src, meta = warm_source(c, w, ref[5][0])
            print(f"--- {kind} {stem} [{ctx['version']}] R {cap:g} MJ, soc {ctx['soc']:g} "
                  f"MJ{', warm from ' + meta['warm_from_start'] if warm else ''}; "
                  f"starts {list(pend)}", flush=True)
            for k in pend:
                mc.solve_one(ctx, fi.DS, cap, k, warm_src=src, warm_meta=meta)
        show_cell(c, w, rows, probe)


def check(cells, show=True):
    from dc_points import world_values
    from dc_run import DT_S
    _, laps = frozen()
    states, pts = {}, []
    for c, w in cells:
        files, mm = read_cell(c, w, world_values(c, w))
        rows, probe = cell_state(c, files, mm)
        states[(c, w)] = (rows, probe)
        if show:
            show_cell(c, w, rows, probe)
        for kind, stem, st, _, _, best in rows:
            if kind != "ref":
                continue
            ok = pt_ok(None if best is None or st != "DONE" else best[1],
                       laps.get((c, "fast", stem)), laps.get((c, "slow", stem)), DT_S)
            pts.append(ok)
            if show and ok is not None:
                print(f"  PT {stem}: {'PASS' if ok else 'PREDICTION MISSED'} (ends "
                      f"{laps[(c, 'fast', stem)]:.3f} .. {laps[(c, 'slow', stem)]:.3f} s)")
    j = judge(states)
    judged = [p for p in pts if p is not None]
    j["PT"] = (None if len(judged) < len(pts) else all(judged)) if pts else None
    if show:
        print("\n=== predictions ===")
        for k in ("PX0", "PK1", "PK2", "PT"):
            v = j[k]
            print(f"  {k}: {'NOT JUDGED (incomplete)' if v is None else ('PASS' if v else 'PREDICTION MISSED')}")
    return states, j


def plan(cells):
    states, _ = check(cells, show=False)
    print("=== crossover plan: run order ===")
    total = 0
    for i, (c, w) in enumerate(cells, 1):
        rows, probe = states[(c, w)]
        n = sum(len(r[4]) for r in rows if r[2] == "TODO")
        total += n
        waits = [f"{r[0]} {r[1]}" for r in rows if r[2] == "WAIT"]
        print(f"{i}. {c}:{w} ({METRIC[c]})  solves listed now {n}"
              + (f"; waiting: {', '.join(waits)}" if waits else ""))
        show_cell(c, w, rows, probe)
    print(f"solves listed now: {total} (r27 and free-lap counts appear once their "
          f"inputs are on disk)")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("mode", choices=("plan", "run", "check"))
    ap.add_argument("--cells", nargs="+", default=None, help="circuit:lamNN tokens")
    a = ap.parse_args()
    order = order_now()
    cells = parse_cells(a.cells, order) if a.cells else order
    {"plan": plan, "run": run, "check": check}[a.mode](cells)


if __name__ == "__main__":
    main()