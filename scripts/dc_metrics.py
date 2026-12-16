"""D-C step 4: hazard removed per tenth, and predictions PD-A1, PD-A2,
PD-B1. R26 Issue 21 base, T2 model car; reads saved laps only.
D-A: max S- bound over the circuit's windows (h1_map_v20 kernels). D-B: 1 - FLAT time
share on Omega_P (flatout_index.analyse_lap). Mode: report.

RUN 1 RECORD (data\\dc_metrics_report.txt). Checks: D-A H0-H7 and D-B C0/C1 PASS on all
40 points and 4 anchors (largest H1 |dv| 2.87 km/h, Monza slow, tol 3.0).
  PD-A1 PREDICTION MISSED (25 judged, 1 miss: Suzuka slow C5.2.9 4.5 MJ context removes
        8.8 km/h; predicted to add). Not judged (|removed| <= 1 km/h): every C5.2.10
        point (removed 0.0, Monza fast 5 MJ +0.3) and C5.2.8 except Monza fast 335 (+2.2).
        The fast-car-only knobs leave H_A unchanged; the basis given for them was wrong.
  PD-A2 PASS (4 of 4 cells; C5.2.10 scores 0.00 everywhere).
  PD-B1 PREDICTION MISSED (20 judged, 1 miss: Monza fast C5.2.7 375 kW context makes the
        lap more flat-out, not-flat 39.1 -> 29.4 %). Monza fast C5.2.7 325 / 300 move the
        other way from the prediction but inside resolution (-1.5 / -1.4 pp, res 2.6).
D-A ranking (km/h per 0.1 s), first: C5.2.9 in Suzuka fast (3 MJ +7.09), Monza fast
(3.5 MJ +8.08), Monza slow (3 MJ +4.47); C5.2.7 325 kW in Suzuka slow (+12.47).
Context: 375 kW adds 21.7-58.6 km/h of S- hazard in every cell; 4.5 MJ adds 11-12 km/h
in three cells.
D-B ranking (pp per 0.1 s), first: C5.2.8 (Suzuka fast, both Monza), C5.2.7 300 kW
(Suzuka slow); C5.2.10 makes the lap least flat-out (-1.1 to -6.6).
Disclosures: H_A sits in a floor-censored window (C) at almost every point, so H_A is a
lower bound and "removed" is a difference of lower bounds, not a bound; the worst window
moves at Monza fast (W1 -> W5 at C5.2.7 325 and C5.2.9 3.5 / 3) and Monza slow (W6 at
375 kW); D-B FLAT is relative to each set's own ceiling (decision 100).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import dc_points as dp  # noqa: E402
import dc_run as dr  # noqa: E402

DT_S = dr.DT_S                     # NOT RANKED below this lap cost (decision 90)
TENTH_S = 0.1
RES_A_KMH = 1.0                    # = h1_map_v20 PRED P4_PEAK_RES_KMH (test)
RES_F = 0.02                       # = stresstest.hazard.flatout.RES_F (test)
PDB1_SIGN = {"C5.2.10": -1, "C5.2.9": -1, "C5.2.7": +1, "C5.2.8": +1}


# ----------------------------------------------------------------- kernels ------
def worst_window(rows):
    """(H_A km/h, window index, censored) over a cell's window rows; None if no bound."""
    b = np.array([r["bound"] for r in rows], float)
    if not np.any(np.isfinite(b)):
        return None
    i = int(np.nanargmax(b))
    return float(b[i]), int(rows[i]["w"]), bool(rows[i]["rej_m"] > 0)


def res_b(a, b):
    """D-B resolution for comparing two laps: max(RES_F, S1, ramp floor of either)."""
    return float(max(RES_F, a["s1"], b["s1"], a["floor"], b["floor"]))


def score(removed, cost, dt=DT_S):
    """Hazard removed per 0.1 s of lap time; None = NOT RANKED (cost below dt)."""
    if removed is None or cost is None or cost < dt:
        return None
    return float(removed) / (float(cost) / TENTH_S)


def ranking(entries):
    """entries: [(point, score or None)]; ranked downward points, best first."""
    r = [(p, s) for p, s in entries if s is not None and not p.context]
    return sorted(r, key=lambda ps: -ps[1])


def judge_sign(items, sign_of):
    """items: [(point, removed, ok, resolution)]. Judged: ok and |removed| > resolution.
    Downward points must have sign sign_of(point), context points the opposite.
    Returns (verdict or None, n judged, missed points)."""
    n, miss = 0, []
    for p, removed, ok, res in items:
        if not ok or removed is None or abs(removed) <= res:
            continue
        n += 1
        if np.sign(removed) != sign_of(p) * (-1 if p.context else 1):
            miss.append(p)
    return (None if n == 0 else not miss), n, miss


def sign_items(der, key_r, key_s, key_ok, res_of):
    """Judged population: ranked downward points and every context point that is ok."""
    return [(d["p"], d[key_r], d[key_ok] and (d["p"].context or d[key_s] is not None),
             res_of(d)) for rows in der.values() for d in rows]


def judge_pda2(rank_by_cell):
    """C5.2.7's best ranked point above C5.2.10's, every cell where both are ranked."""
    n, miss = 0, []
    for cell, rk in rank_by_cell.items():
        pos = {}
        for i, (p, _) in enumerate(rk):
            pos.setdefault(p.knob, i)
        if "C5.2.7" in pos and "C5.2.10" in pos:
            n += 1
            if pos["C5.2.7"] > pos["C5.2.10"]:
                miss.append(cell)
    return (None if n == 0 else not miss), n, miss


# ----------------------------------------------------------------- driver -------
def lap_of(st, rk, anchor_lap):
    return anchor_lap if st == "SKIP" else (rk[0][1] if st == "REUSE" else None)


def da_cell(lap, stem, cap, wb, sbs, q):
    """D-A on one lap under one rule set: (H_A, window, censored, checks ok, e1 max)."""
    import h1_map_v20 as hm
    if stem not in sbs:
        sbs[stem] = hm.set_build(stem, wb)
    sb = sbs[stem]
    s = np.asarray(lap["s"], float)
    h0 = (dp.world_problem(lap, *q, hm.STAMP_RTOL) is None and len(s) == len(wb["s_c"])
          and np.allclose(s, wb["s_c"], rtol=0.0, atol=1e-6))
    budget = min(cap, sb["rules"]["soc_window"])
    v_l, pk_l = np.asarray(lap["v"], float), np.asarray(lap["p_k"], float)
    rows = []
    for x in wb["wins"]:
        nd = x.nodes
        r = hm.window_row(v_l[nd], pk_l[nd], wb["kappa_c"][nd], wb["theta_c"][nd],
                          wb["h"], budget_mj=budget, v_valid=sb["v_valid"],
                          v_top=sb["v_top"], dp_jump=sb["dp_jump"], phys=sb["phys"])
        r["w"] = x.index
        rows.append(r)
    chk = hm.cell_checks(rows)
    ww = worst_window(rows)
    return dict(H=None if ww is None else ww[0], w=None if ww is None else ww[1],
                cens=None if ww is None else ww[2], ok=bool(h0 and all(chk.values())),
                e1=float(max(r["e1"] for r in rows)), budget=budget,
                fails=[k for k, v in chk.items() if not v] + ([] if h0 else ["H0"]))


def db_lap(lap, stem, geos):
    import flatout_index as fi
    if stem not in geos:
        geos[stem] = fi.geometry(stem)
    a = fi.analyse_lap(lap, geos[stem])
    return dict(H=1.0 - float(a["sh"]["time"]["flat"]), s1=float(a["s1"]),
                floor=float(a["floor"]), ok=bool(a["c0"] and a["c1"]))


def collect():
    import h1_map_v20 as hm
    p7, cell = dp.anchor_p7(), dp.cell_kph()
    out = {}
    for c in dp.CIRCUITS:
        for w in dp.WORLDS:
            wb = hm.world_build(c, w)
            q = (wb["q_d"], wb["grip"].mu, wb["grip"].q_l)
            dp._set(c, w)
            rk_a, _, _ = dp.point_state(dp.ANCHOR_SET, dp.ANCHOR_CAP)
            a_lap = rk_a[0][1] if rk_a else None
            sbs, geos = {}, {}
            anc = None
            if a_lap is not None:
                anc = dict(lap=float(a_lap["lap"]),
                           A=da_cell(a_lap, dp.ANCHOR_SET, dp.ANCHOR_CAP, wb, sbs, q),
                           B=db_lap(a_lap, dp.ANCHOR_SET, geos))
            pts = []
            for p, st, rk, _, _ in dr.cell_states(c, w, p7, cell, q):
                lap = lap_of(st, rk, a_lap)
                row = dict(p=p, st=st, lap=None if lap is None else float(lap["lap"]))
                if lap is not None and anc is not None:
                    row["A"] = da_cell(lap, p.stem, p.cap, wb, sbs, q)
                    row["B"] = db_lap(lap, p.stem, geos)
                pts.append(row)
            out[(c, w)] = dict(anchor=anc, points=pts)
    return out


def derive(cell):
    """Per point: cost, removed A / B, scores, oks (pure on collect() output)."""
    anc = cell["anchor"]
    res = []
    for r in cell["points"]:
        d = dict(p=r["p"], st=r["st"], cost=None, rA=None, rB=None, sA=None, sB=None,
                 okA=False, okB=False, resB=RES_F)
        if anc is not None and r.get("A") is not None:
            d["cost"] = r["lap"] - anc["lap"]
            d["okA"] = anc["A"]["ok"] and r["A"]["ok"] and r["A"]["H"] is not None \
                and anc["A"]["H"] is not None
            d["okB"] = anc["B"]["ok"] and r["B"]["ok"]
            if d["okA"]:
                d["rA"] = anc["A"]["H"] - r["A"]["H"]
            if d["okB"]:
                d["rB"] = 100.0 * (anc["B"]["H"] - r["B"]["H"])          # pp
                d["resB"] = res_b(anc["B"], r["B"])
            d["sA"] = score(d["rA"], d["cost"]) if d["okA"] else None
            d["sB"] = score(d["rB"], d["cost"]) if d["okB"] else None
        res.append(d)
    return res


def report():
    data = collect()
    der = {k: derive(v) for k, v in data.items()}
    rkA, rkB = {}, {}
    for (c, w), rows in der.items():
        anc = data[(c, w)]["anchor"]
        print(f"=== D-C metrics {c} {w} (R26 Iss21 base, T2 model car) ===")
        if anc is None:
            print("  anchor missing: cell not judged")
            continue
        print(f"  anchor: lap {anc['lap']:.3f} s; H_A {anc['A']['H']:.1f} km/h (W"
              f"{anc['A']['w']}{' C' if anc['A']['cens'] else ''}, checks "
              f"{'PASS' if anc['A']['ok'] else 'FAIL ' + ','.join(anc['A']['fails'])}); "
              f"not-flat {100 * anc['B']['H']:.1f} %")
        for d, r in zip(rows, data[(c, w)]["points"]):
            p, A = d["p"], r.get("A")
            if A is None:
                print(f"  {p.knob:7s} {p.value:6g}: {d['st']} (no lap)")
                continue
            fa = "" if A["ok"] else f" A-FAIL {','.join(A['fails'])}"
            print(f"  {p.knob:7s} {p.value:6g}{' ctx' if p.context else '    '} {d['st']:6s}"
                  f" cost {1e3 * d['cost']:+7.1f} ms | H_A {A['H']:6.1f} W{A['w']}"
                  f"{'C' if A['cens'] else ' '} rem {_f(d['rA'], '+6.1f')} km/h "
                  f"/0.1s {_f(d['sA'], '+6.2f')} | not-flat {100 * r['B']['H']:5.1f} % "
                  f"rem {_f(d['rB'], '+5.1f')} pp (res {100 * d['resB']:.1f}) /0.1s "
                  f"{_f(d['sB'], '+6.2f')}{fa}")
        rkA[(c, w)] = ranking([(d["p"], d["sA"]) for d in rows])
        rkB[(c, w)] = ranking([(d["p"], d["sB"]) for d in rows])
        for name, rk, unit in (("D-A", rkA[(c, w)], "km/h"), ("D-B", rkB[(c, w)], "pp")):
            print(f"  ranking {name} [{unit} per 0.1 s]: " + (", ".join(
                f"{p.knob} {p.value:g} ({s:+.2f})" for p, s in rk) or "none ranked"))
    v1 = judge_sign(sign_items(der, "rA", "sA", "okA", lambda d: RES_A_KMH),
                    lambda p: 1)
    v2 = judge_pda2(rkA)
    v3 = judge_sign(sign_items(der, "rB", "sB", "okB", lambda d: 100.0 * d["resB"]),
                    lambda p: PDB1_SIGN[p.knob])
    for name, (v, n, miss) in (("PD-A1 (sign, D-A)", v1), ("PD-A2 (C5.2.7 above C5.2.10)",
                                                             v2), ("PD-B1 (sign, D-B)", v3)):
        verdict = "NOT JUDGED" if v is None else ("PASS" if v else "PREDICTION MISSED")
        what = ", ".join(f"{m.knob} {m.value:g}" if hasattr(m, "knob") else
                         f"{m[0]} {m[1]}" for m in miss)
        print(f"Prediction {name}: {verdict} ({n} judged{'; missed: ' + what if miss else ''})")
    make_figures(data, der)
    return data, der


def _f(x, fmt):
    return "   n/a" if x is None else format(x, fmt)


def make_figures(data, der):
    import matplotlib.pyplot as plt
    cells = list(der)
    cols = {"C5.2.10": "tab:green", "C5.2.7": "tab:red", "C5.2.8": "tab:purple",
            "C5.2.9": "tab:blue"}
    f, axs = plt.subplots(1, len(cells), figsize=(4 * len(cells), 3.4), squeeze=False)
    for ax, k in zip(axs[0], cells):
        pts = [r for r in data[k]["points"] if r.get("A") is not None]
        ax.bar(range(len(pts)), [r["A"]["e1"] for r in pts],
               color=[cols[r["p"].knob] if r["A"]["ok"] else "k" for r in pts])
        ax.axhline(3.0, color="k", ls="--", lw=0.8, label="E1 tol 3 km/h")
        ax.set_xticks(range(len(pts)), [f"{r['p'].value:g}" for r in pts], fontsize=6,
                      rotation=90)
        ax.set_title(f"{k[0]} {k[1]}", fontsize=8)
        ax.grid(alpha=0.3, axis="y")
    axs[0, 0].set_ylabel("D-A H1 check: max |dv| [km/h]\n(black = a check FAILED)")
    axs[0, 0].legend(fontsize=6)
    f.tight_layout()
    f.savefig(HERE / "dc_metrics_validation.png", dpi=130)
    plt.close(f)

    f, axs = plt.subplots(2, len(cells), figsize=(4 * len(cells), 6.6), squeeze=False)
    for j, k in enumerate(cells):
        for i, (key, lab) in enumerate((("rA", "D-A hazard removed [km/h]"),
                                        ("rB", "D-B not-flat removed [pp]"))):
            ax = axs[i, j]
            for d in der[k]:
                if d[key] is None or d["cost"] is None:
                    continue
                ax.scatter(1e3 * d["cost"], d[key], color=cols[d["p"].knob],
                           marker="^" if d["p"].context else "o", s=28)
                ax.annotate(f"{d['p'].value:g}", (1e3 * d["cost"], d[key]), fontsize=6,
                            xytext=(3, 2), textcoords="offset points")
            ax.axvline(1e3 * DT_S, color="k", ls=":", lw=0.8)
            ax.axhline(0.0, color="k", lw=0.6)
            ax.grid(alpha=0.3)
            if j == 0:
                ax.set_ylabel(lab, fontsize=8)
            if i == 0:
                ax.set_title(f"{k[0]} {k[1]}", fontsize=8)
            else:
                ax.set_xlabel("lap cost vs anchor [ms]", fontsize=8)
    for kn, c in cols.items():
        axs[0, 0].scatter([], [], color=c, label=kn)
    axs[0, 0].legend(fontsize=6)
    f.suptitle("D-C: hazard removed against lap time (R26 base; triangles = context "
               "points; dotted = 24.9 ms)", fontsize=9)
    f.tight_layout()
    f.savefig(HERE / "dc_metrics_engineering.png", dpi=130)
    plt.close(f)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("mode", choices=("report",))
    ap.parse_args()
    report()


if __name__ == "__main__":
    main()