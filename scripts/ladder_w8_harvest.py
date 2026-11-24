"""Ladder W8 diagnostic: does the C5.2.7 absolute-power bound bind on HARVEST?

Why. The ladder (ladder_w8.py, Group 24) listed C5.2.7 (350 -> 375 kW) as inert in T2
qualifying because every quali DEPLOY cap sits at or below it. But the solver applies
C5.2.7 to the absolute MGU-K DC power, both signs (collocation C2': |P_k| <=
ers_abs_cap_kw, nodes and midpoints), so it also caps the HARVEST rate. The report
shows the 4 MJ reference W8 peak at 290.4-290.5 km/h for r26 and all three rungs and
303.4 km/h in r27: +12.95 km/h, all of it in the interaction term. If the harvest
bound binds, R27's 375 kW is a fourth single change the ladder did not isolate, and
that "interaction" is (at least partly) a missing rung -- a design error in the
inertness list, not a rule interaction.

What it measures (no solve; reads the saved reference laps of the ladder protocol --
the same best-of-K lap ladder_w8 uses for each set and cap):
  at_harvest  nodes + midpoints with P_k <= -(1 - TOL_FRAC) * C5.2.7, and the metres
              they cover (node spacing ds)
  at_deploy   the same on the deploy side, P_k >= (1 - TOL_FRAC) * C5.2.7
  p_min       most negative P_k [kW]

A-priori 
  H1 every R26-based set (r26, r26_l_fuel, r26_l_deploy, r26_l_soc) has harvest at
     -350 kW on > 0 m of the lap, at both caps
  H2 every R27-based set (r27, r27_a5, r27_a7) has harvest at -375 kW on > 0 m, at
     both caps
  H3 deploy reaches C5.2.7 only in r27_a7 (its quali curve IS 375 kW); in every other
     set the deploy side stays below C5.2.7 (0 m)
Correctness (PASS / FAIL):
  D1 every (set, cap) reference found (the ladder report's L1 already passed)
  D2 p_min >= -C5.2.7 - 1 kW in every lap (the bound is respected)
If H1 and H2 hold, C5.2.7 is not inert and needs its own rung (a decision).

RUN RECORD: D1 PASS, D2 PASS (p_min >= -C5.2.7
everywhere). H1 MISSED, H2 MISSED, H3 MISSED.
  Harvest at the bound: 8.5 MJ every set, 228-360 m (-350 R26-based, -375 R27-based);
  4 MJ only r26 itself (42 / 48 m) -- every rung and every R27-based set stays at
  -300 ... -337 kW. Deploy at the bound: r26, fuel, SoC rungs at both caps (744-1254
  m) and a7 (912-1783 m) -- H3 was a bad prediction: under R26 the quali deploy
  plateau IS C5.2.7 (C5.2.8 i gives 800 kW at 200 kph), so R26-curve sets deploy at
  the bound by construction.
  Reading: C5.2.7 is not inert (binds at 8.5 MJ; also lifts R26 deploy) -> decision
  28c added rung r26_l_ers. It does NOT explain the 4 MJ W8 peak jump (nothing near
  the harvest bound at 4 MJ) -> ladder_w8_traces.py.

Run:  .venv\\Scripts\\python scripts\\ladder_w8_harvest.py > data\\ladder_w8_harvest.txt
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import ladder_w8 as L  # noqa: E402

TOL_FRAC = 1e-3          # "at the bound": within 0.1 % of C5.2.7 (0.35-0.375 kW)
BOUND_SLACK_KW = 1.0     # D2 tolerance (IPOPT bound_push / acceptable tolerances)
R26_BASED = ("r26",) + L.RUNGS
R27_BASED = (L.FULL,) + L.BRACKETS


def ok(flag):
    return "PASS" if flag else "FAIL"


def pred(flag):
    return "PASS" if flag else "PREDICTION MISSED (recorded)"


def bound_use(s, p_k, p_km, cap_kw):
    """Pure. Metres and counts of a lap at the C5.2.7 bound, each sign. Nodes cover
    ds each (periodic mesh: s[0] = 0 .. s[-1] = L, N+1 nodes, node N = node 0);
    midpoints cover ds each too, so a value is reported per family."""
    ds = float(np.mean(np.diff(s)))
    pn = np.asarray(p_k, float)[:-1]                 # drop the periodic duplicate
    pm = np.asarray(p_km, float) if p_km is not None else np.array([])
    thr = (1.0 - TOL_FRAC) * cap_kw
    out = {}
    for name, p in (("node", pn), ("mid", pm)):
        out[name] = dict(n_harv=int(np.sum(p <= -thr)), n_dep=int(np.sum(p >= thr)),
                         m_harv=float(np.sum(p <= -thr) * ds),
                         m_dep=float(np.sum(p >= thr) * ds))
    allp = np.concatenate([pn, pm])
    out["p_min"] = float(np.min(allp))
    out["p_max"] = float(np.max(allp))
    return out


def analyse(inp):
    """Pure. inp = {stem: {"cap_kw": float, "laps": {cap: lap dict or None}}}; a lap
    dict has s, p_k, p_km. Returns per-(set, cap) use, D1, D2, H1-H3."""
    rows, d1, d2 = {}, {}, {}
    for st, v in inp.items():
        for cap, lap in v["laps"].items():
            d1[(st, cap)] = lap is not None
            if lap is None:
                continue
            u = bound_use(lap["s"], lap["p_k"], lap.get("p_km"), v["cap_kw"])
            rows[(st, cap)] = dict(u, cap_kw=v["cap_kw"])
            d2[(st, cap)] = u["p_min"] >= -v["cap_kw"] - BOUND_SLACK_KW

    def harv(st):
        rs = [rows[k] for k in rows if k[0] == st]
        return bool(rs) and all(r["node"]["m_harv"] + r["mid"]["m_harv"] > 0 for r in rs)

    def dep(st):
        rs = [rows[k] for k in rows if k[0] == st]
        return any(r["node"]["m_dep"] + r["mid"]["m_dep"] > 0 for r in rs)

    present = {k[0] for k in rows}
    h = {}
    if set(R26_BASED) <= present:
        h["H1"] = all(harv(st) for st in R26_BASED)
    if set(R27_BASED) <= present:
        h["H2"] = all(harv(st) for st in R27_BASED)
    if (set(R26_BASED) | set(R27_BASED)) <= present:
        h["H3"] = dep("r27_a7") and not any(dep(st) for st in present if st != "r27_a7")
    return dict(rows=rows, D1=(all(d1.values()) and bool(d1), d1),
                D2=(all(d2.values()) and bool(d2), d2), H=h)


def gather():
    """Each set's protocol reference lap per cap (ladder_w8 selection rule)."""
    from stresstest.rulebook.loader import load_rulebook
    dummy = np.array([0])                     # W8 peak not needed here
    inp = {}
    for st in L.SETS:
        cap_kw = float(load_rulebook(st).values["C5.2.7"].value)
        laps = {}
        for cap in L.caps_of(st):
            lite = {k: L.load_ref_lite(st, cap, k, dummy) for k in L.STARTS_K8}
            laps_ok = {k: d["lap"] for k, d in lite.items() if L.ref_ok(d)}
            need, _ = L.starts_used(laps_ok, {k for k, d in lite.items() if d is not None})
            rk = L.ranked(laps_ok, need)
            if not rk:
                laps[cap] = None
                continue
            d = np.load(L.ref_file(st, cap, rk[0][0]))
            laps[cap] = dict(s=d["s"], p_k=d["p_k"],
                             p_km=d["p_km"] if "p_km" in d.files else None,
                             start=rk[0][0])
        inp[st] = dict(cap_kw=cap_kw, laps=laps)
    return inp


def report(res, inp):
    print("=== ladder W8 harvest-bound diagnostic (C5.2.7 on |P_k|, both signs) ===")
    print("  set            cap   C5.2.7  start   p_min    harvest@bound m (node/mid)"
          "   deploy@bound m (node/mid)")
    for (st, cap), r in sorted(res["rows"].items(), key=lambda x: (L.SETS.index(x[0][0]),
                                                                  -x[0][1])):
        print(f"  {st:<14s} {cap:4g}  {r['cap_kw']:6.0f}  "
              f"{inp[st]['laps'][cap]['start']:>6s}  {r['p_min']:7.1f}    "
              f"{r['node']['m_harv']:7.0f} / {r['mid']['m_harv']:7.0f}"
              f"          {r['node']['m_dep']:6.0f} / {r['mid']['m_dep']:6.0f}")
    for k in ("D1", "D2"):
        flag, det = res[k]
        bad = [x for x, v in det.items() if not v]
        print(f"{k}: {ok(flag)}" + (f"  failing: {bad}" if bad else ""))
    gate = res["D1"][0] and res["D2"][0]
    for k in ("H1", "H2", "H3"):
        if k not in res["H"]:
            print(f"{k}: n/a (sets missing)")
        elif not gate:
            print(f"{k}: withheld (a correctness check failed)")
        else:
            print(f"{k}: {pred(res['H'][k])}")


def main():
    inp = gather()
    res = analyse(inp)
    report(res, inp)


if __name__ == "__main__":
    main()