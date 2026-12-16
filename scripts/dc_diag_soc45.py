"""D-C diagnostic: why C5.2.9 4.5 MJ (context) lowered H_A at Suzuka slow (dc_metrics
PD-A1 miss). Reads saved laps only. W8 of the anchor (r26 8.5 MJ) vs r26_l_soc 8.5 MJ,
Suzuka slow (prediction) and Suzuka fast (control, no prediction).
Prediction PX (registered before the run), Suzuka slow W8:
  (i)  binds_m False at both points (the S- budget does not bind in W8);
  (ii) the 4.5 MJ fast lap enters W8 >= 1 km/h slower than the anchor's.
Mode: report.

RUN 1 RECORD (data\\dc_diag_soc45_report.txt). PX (i) PREDICTION MISSED: the budget binds
in W8 at both points (harvest 4.00 / 4.50 MJ). PX (ii) PREDICTION MISSED: entry 73.0 km/h
at both; the fast lap is unchanged to the peak (290.43 / 290.49) and up to ~10 km/h
faster after it.. What moved, Suzuka slow: the S- scan fell 241.90 -> 220.30
while S-+ rose 225.09 -> 233.05 (bound S- -> S-+); S- harvest start a_m 6 -> 7 and
floor-rejected S- starts rej_m 6 -> 7. Control, Suzuka fast: rej_m 5 -> 5, S-+ 235.40 ->
246.43 (+11.0, the predicted direction). Reading (measured): the larger budget pushes one
more S- start below the cap table's lower edge; it is rejected and the S- maximum is cut
off there (floor censoring). The +8.8 km/h "removed" at Suzuka slow 4.5 MJ
is therefore a censoring effect, not a measured hazard reduction: the 4.5 MJ bound
(233.05) is a lower bound and does not show the legal worst fell below 241.90.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import dc_points as dp  # noqa: E402

WINDOW = 8
STEMS = ("r26", "r26_l_soc")
ENTRY_RES_KMH = 1.0                 # = dc_metrics.RES_A_KMH (test)
FIELDS = ("peak_fast", "h0", "hsm", "hsp", "bound", "src", "a_m", "binds_m",
          "harvest_mj", "rej_m")


def judge_px(rows):
    """rows: {stem: row dict with 'v_in', 'binds_m'} for Suzuka slow. None if missing."""
    if any(s not in rows for s in STEMS):
        return None, None
    a, b = rows["r26"], rows["r26_l_soc"]
    return (not a["binds_m"] and not b["binds_m"],
            bool(a["v_in"] - b["v_in"] >= ENTRY_RES_KMH))


def w8_row(c, w, stem):
    import h1_map_v20 as hm
    wb = hm.world_build(c, w)
    dp._set(c, w)
    rk, _, miss = dp.point_state(stem, 8.5)
    if not rk or miss:
        return None, None
    lap = rk[0][1]
    sb = hm.set_build(stem, wb)
    x = next(x for x in wb["wins"] if x.index == WINDOW)
    nd = x.nodes
    v, pk = np.asarray(lap["v"], float), np.asarray(lap["p_k"], float)
    r = hm.window_row(v[nd], pk[nd], wb["kappa_c"][nd], wb["theta_c"][nd], wb["h"],
                      budget_mj=min(8.5, sb["rules"]["soc_window"]), v_valid=sb["v_valid"],
                      v_top=sb["v_top"], dp_jump=sb["dp_jump"], phys=sb["phys"])
    r.update(v_in=3.6 * float(v[nd[0]]), v_out=3.6 * float(v[nd[-1]]),
             budget=min(8.5, sb["rules"]["soc_window"]), start=rk[0][0])
    prof = (np.asarray(wb["s_c"])[nd], 3.6 * v[nd])
    return r, prof


def report():
    import matplotlib.pyplot as plt
    out, profs = {}, {}
    for w in ("slow", "fast"):
        print(f"=== suzuka {w} W{WINDOW}: anchor r26 vs r26_l_soc (both 8.5 MJ) ===")
        for st in STEMS:
            r, prof = w8_row("suzuka", w, st)
            if r is None:
                print(f"  {st}: no best-of lap")
                continue
            out[(w, st)], profs[(w, st)] = r, prof
            print(f"  {st:10s} '{r['start']}' B {r['budget']:g} MJ: entry {r['v_in']:.1f} "
                  f"exit {r['v_out']:.1f} km/h | " + ", ".join(
                      f"{k} {r[k]:.2f}" if isinstance(r[k], (float, np.floating))
                      else f"{k} {r[k]}" for k in FIELDS))
    i, ii = judge_px({st: out[("slow", st)] for st in STEMS if ("slow", st) in out})
    for name, v in (("PX (i) budget not binding in W8, both", i),
                    ("PX (ii) 4.5 MJ entry >= 1 km/h slower", ii)):
        print(f"Prediction {name}: " + ("NOT JUDGED" if v is None else
                                        "PASS" if v else "PREDICTION MISSED"))
    f, axs = plt.subplots(1, 2, figsize=(11, 3.6))
    for ax, w in zip(axs, ("slow", "fast")):
        for st, ls in zip(STEMS, ("-", "--")):
            if (w, st) in profs:
                s, v = profs[(w, st)]
                ax.plot(s, v, ls=ls, label=f"{st} fast lap")
        ax.set_title(f"suzuka {w}: fast-car speed through W{WINDOW}", fontsize=9)
        ax.set_xlabel("s [m]")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    axs[0].set_ylabel("v [km/h]")
    f.tight_layout()
    f.savefig(HERE / "dc_diag_soc45_validation.png", dpi=130)
    plt.close(f)
    f, ax = plt.subplots(figsize=(8, 3.6))
    keys = [k for k in out]
    x = np.arange(len(keys))
    for j, (fld, lab) in enumerate((("v_in", "entry"), ("peak_fast", "fast peak"),
                                    ("bound", "S- bound H1"))):
        ax.bar(x + (j - 1) * 0.25, [out[k][fld] for k in keys], 0.25, label=lab)
    ax.set_xticks(x, [f"{w}\n{st}" for w, st in keys], fontsize=8)
    ax.set_ylabel("km/h")
    ax.set_title(f"Suzuka W{WINDOW}: entry, fast-car peak and S- bound", fontsize=9)
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3, axis="y")
    f.tight_layout()
    f.savefig(HERE / "dc_diag_soc45_engineering.png", dpi=130)
    plt.close(f)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("mode", choices=("report",))
    ap.parse_args()
    report()


if __name__ == "__main__":
    main()