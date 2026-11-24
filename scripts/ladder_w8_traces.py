"""Ladder W8 diagnostic: where does the R27 4 MJ lap get its +13 km/h on W8?

Why (decision 28c, part b). In the ladder (ladder_w8.py run 1) the 4 MJ REFERENCE W8
peak is 290.4-290.5 km/h for r26 and every single-change rung, and 303.4 km/h for
r27 (a5 303.7): +12.95 km/h, all of it in the interaction term. ladder_w8_harvest.py
showed it is not the C5.2.7 harvest bound (nothing touches it at 4 MJ outside r26).
This script reads the saved reference laps -- no solve -- and measures, over W8 and
a lead-in before it, what the R27 lap does differently: entry speed, stored energy
at entry, deploy and harvest energy inside W8, how much of W8 deploys at the
set's own deploy cap, and where the peak sits.

Measured per (set, cap), protocol reference lap (ladder_w8 selection rule):
  v_in, v_peak, s_peak   speed at W8 entry, W8 peak and its position [km/h, m]
  E_in, E_out            stored energy at W8 entry / exit [MJ] (E(0) = full)
  dep, harv              deploy / harvest energy inside W8 [MJ], from the DC ledger
                         dE/ds = -P_k / (1000 v) (collocation docstring), trapezoid
                         on the nodes
  m_cap                  metres of W8 with P_k >= 0.99 x the set's quali deploy cap
                         at that speed (mguk_deploy_dc: min(C5.2.8 curve, C5.2.7))
  s_cut                  last W8 node before the peak with P_k > 1 kW, i.e. where
                         deploy stops on the way to the peak [m]

Correctness (PASS / FAIL):
  C1 every (set, cap) reference found
  C2 energy ledger closes over W8: |(E_in - E_out) - (dep - harv)| <= LEDGER_TOL_MJ
     (trapezoid vs the solver's collocation quadrature; a large residual means the
     integration or the node mapping is wrong, not the physics)
  C3 W8 nodes contiguous and the lead-in does not wrap the lap

A-priori 
  T1 r27 spends more deploy energy inside W8 at 4 MJ than r26 AND than every single
     rung: dep(r27) - max(dep(r26), dep(rungs)) > 0.05 MJ
  T2 the jump is not the corner exit: every set's 4 MJ W8 entry speed is within
     2 km/h of r26's
  T3 the R27 4 MJ lap enters W8 with at least as much stored energy as r26:
     E_in(r27) >= E_in(r26) - 0.05 MJ
  (8.5 MJ is reported for contrast; no prediction.)

RUN RECORD: C1-C3 PASS (ledger |residual|
<= 0.001 MJ). T1 PASS, T2 PASS, T3 PASS.
  4 MJ:  r27 dep 1.941 MJ in W8 (r26 1.727, rungs 1.655-1.784); at cap 360 m (<= 264);
         v_in 73.0 km/h in every set; E_in 4.11 (r26 3.82; SoC rung 4.14); peak 303.4 at
         3361 m vs 290.4-290.5 at 3265-3307 m. SoC rung exits W8 with 2.88 MJ (r26
         2.57): it has the energy and does not spend it on W8. Deploy rung (flat 300
         kW) holds the cap ~100 m longer than r26 but enters with 3.80 MJ.
  8.5 MJ: same pattern, smaller (r27 peak 317.1 vs 310.7-313.4).
  Inferred mechanism (not tested, decision 28c stop rule): deploy cap shape x energy
  window -- see ladder_w8.py RUN 2.

Run:  .venv\\Scripts\\python scripts\\ladder_w8_traces.py > data\\ladder_w8_traces.txt
Figures (scripts/): ladder_w8_traces_validation.png (ledger residual per set and
cap; P_k against each set's deploy cap through W8 at 4 MJ), and
ladder_w8_traces_engineering.png (v, P_k, E through the lead-in and W8 at 4 MJ for
r26, the rungs and r27).
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import ladder_w8 as L  # noqa: E402

SETS = (L.BASE,) + L.RUNGS + (L.FULL,)
LEAD_M = 600.0           # lead-in before W8 shown and checked for wrap [m]
LEDGER_TOL_MJ = 0.03
CAP_FRAC = 0.99
DEPLOY_ON_KW = 1.0
T1_MARGIN_MJ = 0.05
T2_KMH = 2.0
T3_MARGIN_MJ = 0.05
KMH = L.MS_TO_KMH


def ok(flag):
    return "PASS" if flag else "FAIL"


def pred(flag):
    return "PASS" if flag else "PREDICTION MISSED (recorded)"


def window_metrics(s, v, E, p_k, cap_kw_at_node, nodes):
    """Pure. W8 metrics of one lap; s [m], v [m/s], E [MJ], p_k [kW], cap at each
    node [kW]; nodes = W8 node indices (contiguous)."""
    n = np.asarray(nodes, int)
    sw, vw, pw, cw = s[n], v[n], p_k[n], cap_kw_at_node[n]
    f = pw / (1000.0 * vw)                       # MJ per m (DC ledger integrand)
    ds = np.diff(sw)
    seg = lambda g: float(np.sum(0.5 * (g[:-1] + g[1:]) * ds))   # noqa: E731
    dep = seg(np.maximum(f, 0.0))
    harv = -seg(np.minimum(f, 0.0))
    i_pk = int(np.argmax(vw))
    on = np.where(pw[: i_pk + 1] > DEPLOY_ON_KW)[0]
    at_cap = (pw >= CAP_FRAC * cw) & (cw > DEPLOY_ON_KW)
    m_cap = float(np.sum(at_cap[:-1] * ds))
    return dict(v_in=float(vw[0]) * KMH, v_peak=float(vw[i_pk]) * KMH,
                s_peak=float(sw[i_pk]), E_in=float(E[n[0]]), E_out=float(E[n[-1]]),
                dep=dep, harv=harv, m_cap=m_cap,
                s_cut=float(sw[on[-1]]) if on.size else float("nan"),
                ledger=float((E[n[0]] - E[n[-1]]) - (dep - harv)))


def analyse(inp):
    """Pure. inp = {"nodes": W8 indices, "laps": {(set, cap): lap or None}} where a lap
    has s, v, E, p_k, cap_kw (deploy cap at each node). Returns metrics, C1-C3, T1-T3."""
    nodes = np.asarray(inp["nodes"], int)
    rows, c1 = {}, {}
    contiguous = bool(np.all(np.diff(nodes) == 1))
    wraps = {}
    for key, lap in inp["laps"].items():
        c1[key] = lap is not None
        if lap is None:
            continue
        s = np.asarray(lap["s"], float)
        wraps[key] = s[nodes[0]] - LEAD_M < s[0]
        rows[key] = window_metrics(s, np.asarray(lap["v"], float),
                                   np.asarray(lap["E"], float),
                                   np.asarray(lap["p_k"], float),
                                   np.asarray(lap["cap_kw"], float), nodes)
    c2 = {k: abs(r["ledger"]) <= LEDGER_TOL_MJ for k, r in rows.items()}
    out = dict(rows=rows, C1=(bool(c1) and all(c1.values()), c1),
               C2=(bool(c2) and all(c2.values()), c2),
               C3=(contiguous and not any(wraps.values()),
                   dict(contiguous=contiguous, wraps=[k for k, w in wraps.items() if w])),
               T={})
    lo = min(c for _, c in inp["laps"])
    have = lambda st: (st, lo) in rows                       # noqa: E731
    rungs = [st for st in L.RUNGS if have(st)]
    if have(L.BASE) and have(L.FULL) and rungs:
        r0, rf = rows[(L.BASE, lo)], rows[(L.FULL, lo)]
        others = [r0["dep"]] + [rows[(st, lo)]["dep"] for st in rungs]
        out["T"]["T1"] = rf["dep"] - max(others) > T1_MARGIN_MJ
        out["T"]["T2"] = all(abs(rows[(st, lo)]["v_in"] - r0["v_in"]) <= T2_KMH
                             for st in rungs + [L.FULL])
        out["T"]["T3"] = rf["E_in"] >= r0["E_in"] - T3_MARGIN_MJ
    return out


def gather(nodes):
    from stresstest.physics.powertrain import mguk_deploy_dc
    from stresstest.rulebook.loader import load_rulebook
    from stresstest.rulebook.session import quali_deploy_curve
    laps = {}
    for st in SETS:
        rb = load_rulebook(st)
        curve, cap7 = quali_deploy_curve(rb), float(rb.values["C5.2.7"].value)
        for cap in L.caps_of(st):
            lite = {k: L.load_ref_lite(st, cap, k, nodes) for k in L.STARTS_K8}
            laps_ok = {k: d["lap"] for k, d in lite.items() if L.ref_ok(d)}
            need, _ = L.starts_used(laps_ok, {k for k, d in lite.items() if d is not None})
            rk = L.ranked(laps_ok, need)
            if not rk:
                laps[(st, cap)] = None
                continue
            d = np.load(L.ref_file(st, cap, rk[0][0]))
            v = np.asarray(d["v"], float)
            capk = np.array([float(mguk_deploy_dc(x * KMH, curve, cap7)) for x in v])
            laps[(st, cap)] = dict(s=d["s"], v=v, E=d["E"], p_k=d["p_k"], cap_kw=capk,
                                   start=rk[0][0])
    return dict(nodes=nodes, laps=laps)


def report(res):
    print("=== ladder W8 traces: reference laps over W8 (no solve) ===")
    print("  set            cap  v_in  v_peak  s_peak   E_in  E_out   dep   harv  "
          "m_cap   s_cut  ledger")
    for (st, cap), r in sorted(res["rows"].items(),
                               key=lambda x: (-x[0][1], SETS.index(x[0][0]))):
        print(f"  {st:<14s} {cap:4g} {r['v_in']:5.1f}  {r['v_peak']:6.1f}  "
              f"{r['s_peak']:6.0f}  {r['E_in']:5.2f}  {r['E_out']:5.2f}  "
              f"{r['dep']:5.3f} {r['harv']:5.3f}  {r['m_cap']:5.0f}  {r['s_cut']:6.0f}  "
              f"{r['ledger']:+.3f}")
    for k in ("C1", "C2", "C3"):
        flag, det = res[k]
        bad = [x for x, v in det.items() if not v] if k != "C3" else det
        print(f"{k}: {ok(flag)}" + ("" if flag else f"  {bad}"))
    gate = all(res[k][0] for k in ("C1", "C2", "C3"))
    for k in ("T1", "T2", "T3"):
        if k not in res["T"]:
            print(f"{k}: n/a (sets missing)")
        elif not gate:
            print(f"{k}: withheld (a correctness check failed)")
        else:
            print(f"{k}: {pred(res['T'][k])}")


def make_figures(res, inp):
    import matplotlib.pyplot as plt
    nodes = np.asarray(inp["nodes"], int)
    laps = {k: v for k, v in inp["laps"].items() if v is not None}
    lo = min(c for _, c in laps)
    for k, lap in laps.items():                       # Rule 3: ranges first
        v = np.asarray(lap["v"]) * KMH
        if not (np.all(np.isfinite(v)) and 40.0 < v.min() and v.max() < 380.0):
            raise ValueError(f"{k}: speed outside 40-380 km/h")
    s0 = float(laps[next(iter(laps))]["s"][nodes[0]])
    s1 = float(laps[next(iter(laps))]["s"][nodes[-1]])
    # validation
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.6))
    keys = sorted(res["rows"], key=lambda x: (-x[1], SETS.index(x[0])))
    ax[0].bar(range(len(keys)), [res["rows"][k]["ledger"] for k in keys],
              color=["C0" if k[1] != lo else "C1" for k in keys])
    for y in (-LEDGER_TOL_MJ, LEDGER_TOL_MJ):
        ax[0].axhline(y, ls="--", lw=0.8, color="k")
    ax[0].set_xticks(range(len(keys)), [f"{k[0]} {k[1]:g}" for k in keys], rotation=40,
                     ha="right", fontsize=7)
    ax[0].set_ylabel("(E_in - E_out) - (dep - harv) over W8 [MJ]")
    ax[0].set_title(f"V1  DC ledger closure (C2 band +-{LEDGER_TOL_MJ} MJ)")
    for j, st in enumerate((L.BASE, L.FULL)):
        lap = laps.get((st, lo))
        if lap is None:
            continue
        s = np.asarray(lap["s"])
        m = (s >= s0) & (s <= s1)
        ax[1].plot(s[m], np.asarray(lap["p_k"])[m], color=f"C{j}", label=f"{st} P_k")
        ax[1].plot(s[m], np.asarray(lap["cap_kw"])[m], color=f"C{j}", ls="--", lw=1,
                   label=f"{st} deploy cap")
    ax[1].set_xlabel("s [m]")
    ax[1].set_ylabel("MGU-K DC power [kW]")
    ax[1].set_title(f"V2  P_k vs the set's deploy cap through W8, {lo:g} MJ")
    ax[1].legend(fontsize=8)
    fig.suptitle("Ladder W8 traces -- validation (reference laps, Suzuka Q, T2, ds 6)")
    fig.tight_layout()
    fa = HERE / "ladder_w8_traces_validation.png"
    fig.savefig(fa, dpi=130)
    plt.close(fig)
    # engineering
    fig, ax = plt.subplots(3, 1, figsize=(11, 9), sharex=True)
    for j, st in enumerate(SETS):
        lap = laps.get((st, lo))
        if lap is None:
            continue
        s = np.asarray(lap["s"])
        m = (s >= s0 - LEAD_M) & (s <= s1)
        kw = dict(color=f"C{j}", lw=2.0 if st in (L.BASE, L.FULL) else 1.0,
                  ls="-" if st in (L.BASE, L.FULL) else ":", label=st)
        ax[0].plot(s[m], np.asarray(lap["v"])[m] * KMH, **kw)
        ax[1].plot(s[m], np.asarray(lap["p_k"])[m], **kw)
        ax[2].plot(s[m], np.asarray(lap["E"])[m], **kw)
    for a in ax:
        a.axvspan(s0, s1, color="0.92", zorder=0)
    ax[0].set_ylabel("v [km/h]")
    ax[1].set_ylabel("P_k [kW] (+ deploy)")
    ax[2].set_ylabel("stored energy E [MJ]")
    ax[2].set_xlabel("s [m]  (grey: W8)")
    ax[0].legend(fontsize=8, ncol=3)
    ax[0].set_title(f"E1  lead-in and W8 at {lo:g} MJ: r26 and r27 solid, single rungs dotted")
    fig.tight_layout()
    fb = HERE / "ladder_w8_traces_engineering.png"
    fig.savefig(fb, dpi=130)
    plt.close(fig)
    print(f"figures: {fa.name}, {fb.name} in scripts/")


def main():
    win, _ = L.w8_window()
    inp = gather(np.asarray(win.nodes, int))
    res = analyse(inp)
    report(res)
    make_figures(res, inp)


if __name__ == "__main__":
    main()