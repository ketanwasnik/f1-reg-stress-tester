"""D-C step 1: C5.2.9 state-of-charge activity on the R26 best-of reference laps.

Decision 91 (a): C5.2.9 is a D-C knob (the condition of decision 87 (b) is met by the
D-A S- budget B = min(C5.2.10 cap, C5.2.9 window), which the window sets at every cap
above 4 MJ). This check is CONTEXT for the C5.2.9 sweep, not a gate: it reads the
saved laps, solves nothing, and says which side of the window the lap touches and
where. Tier T2 (legal bound), qualifying, model car, R26 Issue 21; every result is
tagged circuit + world.

MODEL (physics/collocation.py)
  state     E(s) [MJ], store energy above the window floor
  dynamics  dE/ds = - P_k / (1000 v)          (P_k kW, v m/s, deploy positive)
  box       0 <= E <= W,  W = soc_window_mj (C5.2.9, R26 4.0 MJ)
  boundary  E(0) = W (full start), E(L) free (quali)

WHAT A SAVED LAP CAN SHOW. In the transcribed NLP the box multiplier lambda_E(s) >= 0
is complementary to the constraint: lambda_E != 0 only where E sits on a bound (KKT
first-order conditions; Nocedal & Wright, Numerical Optimization, 2nd ed., Thm 12.1).
The saved laps hold E, not lambda_E, so this measures ACTIVITY (E on a bound): a
necessary condition for binding, not a sufficient one (a degenerate active bound can
carry lambda_E = 0). The C5.2.9 sweep, which re-solves with W changed, is the measure
of effect.

LEDGER. Integrating dE/ds over the lap: E(L) = W - deploy + harvest (DC MJ). The saved
deploy / harvest are node trapezoids of the exact max() (collocation.py, not the
softplus of the C5.2.10 integral); E comes from the Hermite-Simpson transcription, so
the two quadratures differ at deploy switches.

CRITERION (registered before the run)
  laps   R26 best-of per (circuit, world, cap): Suzuka, Monza x fast, slow x 8.5, 4 MJ
         = 8 cells, ranked by flatout_index.ref_ranked (D-B's own ranking, as Gate 2b);
         the second-best of each cell printed as context.
  tau    TAU_MJ = 0.05 MJ = cap_check_circuit.HARV_TOL (the decision 84 band); above the
         ~0.04 MJ softplus over-count, which acts on the C5.2.10 integral only.
  C9-0   |E(0) - W| <= tau AND |E(L) - (W - deploy + harvest)| <= tau   diagnostic
  C9-lo  min E <= tau (the store empties somewhere)                    per lap
  C9-hi  after the first node with E < W - tau, some later node has E >= W - tau
         (the store refills to the top)                                per lap, no prediction
  P9     prediction: C9-lo true on all 8 best-of laps (E(L) is free, so energy left at
         the line is wasted). PASS / PREDICTION MISSED; NOT JUDGED if any cell lacks a
         best-of lap or fails C9-0.
  Printed with each lap: s at min E, E(L), and s of the first refill (C9-hi).

RUN 1 RECORD (report saved as data\\soc_check_dc_report.txt). plan: Suzuka / Monza fast
  K = 3 (no escalation), slow K = 8 (escalated) at both caps; best-of starts Suzuka
  fast pert / pert, slow pert6 / pert6; Monza fast pert / pert1, slow pert / pert5
  (8.5 / 4 MJ).
  C9-0  PASS on all 16 laps (best and second); start gap 0.0000 MJ everywhere; largest
        ledger gap 0.0030 MJ (Monza slow 8.5)
  C9-lo True on all 16 laps; min E at 5762 m (Suzuka) and 5746 m (Monza), i.e. the
        last nodes of the lap, E(L) -0.000 MJ everywhere.
  C9-hi True on all 16 laps; first refill to the top band at 804-930 m, except the
        Suzuka slow 8.5 MJ best-of (2899 m; its second-best 1561 m).
  P9    PASS (prediction: C9-lo on all 8 best-of laps).
  Context (not judged): harvest is at the cap (within 0.01 MJ) in 7 of 8 cells; Monza
  fast 8.5 MJ harvests 6.557 MJ, below the 8.5 MJ cap.
  Reading (context, not a result): both sides of the box are active on every lap.
  The top is re-reached early (the store fills again after the first straights), so
  the 4 MJ swing limit, not only the full start, shapes the lap. The floor is reached
  at the line, which is the E(L)-free drain. Limit of the report: s at min E is the
  FIRST node of the global minimum; a floor touch earlier in the lap within tau is not
  excluded by it. Activity is necessary, not sufficient, for binding (as above); the
  C5.2.9 sweep measures the effect.
  Figure reading (validation figure, context, read off the plot): the limit above is
  real at Suzuka. The slow 8.5 MJ best-of sits on the floor mid-lap, about 4600-4800 m
  and again about 5050-5150 m, before the drain at the line; fast 8.5 MJ comes within
  ~0.1 MJ near 5150 m (outside tau). The 4 MJ laps and every Monza lap reach the floor
  only on the final drain. All eight laps reach the top around 2900 m (Suzuka) and
  around 930 m (Monza). The engineering figure's min E and E(L) bars are ~0 everywhere,
  so only the deploy / harvest bars carry information there.

Modes: plan (what is on disk) | report (checks, prediction, two figures).
Figures (local only, not committed): soc_check_dc_validation.png (E(s), both worlds,
both caps, per circuit; bounds and tau bands), soc_check_dc_engineering.png (min E and
E(L) per cell beside deploy and harvest).
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

SET = "r26"
CIRCUITS = ("suzuka", "monza")
WORLDS = ("fast", "slow")
TAU_MJ = 0.05                                   # = cap_check_circuit.HARV_TOL (test)
PRED_LO = True                                  # C9-lo true on every best-of lap


# ----------------------------------------------------------------- kernels ------
def c9_0(E, W, deploy, harvest, tau=TAU_MJ):
    """(ok, start gap, ledger gap): E(0) = W and E(L) = W - deploy + harvest within tau."""
    E = np.asarray(E, float)
    g0 = float(abs(E[0] - W))
    gl = float(abs(E[-1] - (W - float(deploy) + float(harvest))))
    return bool(g0 <= tau and gl <= tau), g0, gl


def c9_lo(E, tau=TAU_MJ):
    """(active, node of min E): the store reaches the floor within tau."""
    E = np.asarray(E, float)
    k = int(np.argmin(E))
    return bool(E[k] <= tau), k


def c9_hi(E, W, tau=TAU_MJ):
    """(active, node of first refill or None): after E first leaves the top band
    (E < W - tau), a later node is back in it (E >= W - tau). E(0) = W by the boundary
    condition, so the start itself never counts."""
    E = np.asarray(E, float)
    below = np.flatnonzero(E < W - tau)
    if below.size == 0:
        return False, None                       # never left the top: nothing to refill
    after = np.flatnonzero(E[below[0]:] >= W - tau)
    if after.size == 0:
        return False, None
    return True, int(below[0] + after[0])


def judge_lap(lap, W, tau=TAU_MJ):
    """All per-lap results for one saved lap dict (s, E, deploy, harvest, lap)."""
    s = np.asarray(lap["s"], float)
    E = np.asarray(lap["E"], float)
    ok0, g0, gl = c9_0(E, W, lap["deploy"], lap["harvest"], tau)
    lo, klo = c9_lo(E, tau)
    hi, khi = c9_hi(E, W, tau)
    return dict(c0=ok0, g0=g0, gl=gl, lo=lo, s_min=float(s[klo]), e_min=float(E[klo]),
                hi=hi, s_refill=None if khi is None else float(s[khi]),
                e_end=float(E[-1]), deploy=float(lap["deploy"]),
                harvest=float(lap["harvest"]), lap=float(lap["lap"]))


def judge(cells):
    """cells: {(circuit, world, cap): {"best": judge_lap dict or None, ...}}.
    Returns (verdict True/False/None, reasons). None = NOT JUDGED."""
    reasons = []
    for key, c in cells.items():
        b = c.get("best")
        if b is None:
            reasons.append(f"{'/'.join(map(str, key))}: no best-of lap")
        elif not b["c0"]:
            reasons.append(f"{'/'.join(map(str, key))}: C9-0 FAIL")
    expected = len(CIRCUITS) * len(WORLDS) * 2
    if len(cells) != expected:
        reasons.append(f"{len(cells)} of {expected} cells")
    if reasons:
        return None, reasons
    return all(c["best"]["lo"] == PRED_LO for c in cells.values()), []


# ----------------------------------------------------------------- driver -------
def _set(circuit, world):
    import flatout_index as fi
    fi.CIRCUIT, fi.WORLD = circuit, world
    return fi


def rules(circuit):
    """(window W, recharge caps) for the circuit under the R26 rulebook."""
    from collocate_gate1 import energy_rules
    from stresstest.rulebook.loader import load_rulebook
    er = energy_rules(load_rulebook(SET), circuit)
    return float(er["soc_window"]), tuple(float(c) for c in er["recharge_caps"])


def cell_keys():
    return [(c, w, cap) for c in CIRCUITS for w in WORLDS for cap in rules(c)[1]]


def plan():
    print(f"=== C5.2.9 activity check: {SET}, best-of references (decision 91) ===")
    for c, w, cap in cell_keys():
        fi = _set(c, w)
        rk, need, esc = fi.ref_ranked(SET, cap)
        print(f"  {c} {w} {cap:g} MJ: {len(rk)} successful references of "
              f"{len(need)} used (escalated {esc}); best "
              f"{rk[0][0] if rk else 'none'}")


def collect():
    cells, figs = {}, {}
    for c, w, cap in cell_keys():
        W = rules(c)[0]
        fi = _set(c, w)
        rk, _, _ = fi.ref_ranked(SET, cap)
        row = {"W": W}
        for slot, item in zip(("best", "second"), rk[:2]):
            k, d = item
            row[slot] = judge_lap(d, W)
            row[slot + "_start"] = k
        row.setdefault("best", None)
        cells[(c, w, cap)] = row
        if rk:
            d = rk[0][1]
            figs[(c, w, cap)] = (rk[0][0], np.asarray(d["s"], float),
                                 np.asarray(d["E"], float), W)
    return cells, figs


def tag(ok, pred=False):
    if ok is None:
        return "NOT JUDGED"
    return "PASS" if ok else ("PREDICTION MISSED" if pred else "FAIL")


def report():
    cells, figs = collect()
    print(f"=== C5.2.9 activity check: {SET} Issue 21, best-of references, "
          f"tau {TAU_MJ:g} MJ (decision 91) ===")
    for (c, w, cap), row in cells.items():
        print(f"--- {c} {w} {cap:g} MJ (W = {row['W']:g} MJ)")
        for slot in ("best", "second"):
            r = row.get(slot)
            if r is None:
                if slot == "best":
                    print("    best-of: none on disk")
                continue
            refill = "none" if r["s_refill"] is None else f"{r['s_refill']:.0f} m"
            print(f"    {slot} '{row[slot + '_start']}' {r['lap']:.3f} s: "
                  f"C9-0 {tag(r['c0'])} (start {r['g0']:.4f}, ledger {r['gl']:.4f} MJ); "
                  f"C9-lo {r['lo']} (min E {r['e_min']:.3f} MJ at {r['s_min']:.0f} m); "
                  f"C9-hi {r['hi']} (first refill {refill}); E(L) {r['e_end']:.3f}; "
                  f"deploy {r['deploy']:.3f}, harvest {r['harvest']:.3f} MJ")
    v, reasons = judge(cells)
    if v is None:
        print(f"Prediction P9 (C9-lo on all 8 best-of laps): NOT JUDGED: "
              f"{'; '.join(reasons)}")
    else:
        print(f"Prediction P9 (C9-lo on all 8 best-of laps): {tag(v, True)}")
    make_figures(cells, figs)
    return cells, v


def make_figures(cells, figs):
    import matplotlib.pyplot as plt
    if not figs:
        return
    f, axs = plt.subplots(len(CIRCUITS), 1, figsize=(12, 3.8 * len(CIRCUITS)),
                          squeeze=False)
    styles = {("fast", 8.5): ("tab:red", "-"), ("fast", 4.0): ("tab:red", "--"),
              ("slow", 8.5): ("tab:blue", "-"), ("slow", 4.0): ("tab:blue", "--")}
    for ax, c in zip(axs[:, 0], CIRCUITS):
        W = None
        for (cc, w, cap), (k, s, E, W) in figs.items():
            if cc != c:
                continue
            col, ls = styles.get((w, cap), ("k", ":"))
            ax.plot(s, E, color=col, ls=ls, lw=1.1, label=f"{w} {cap:g} MJ '{k}'")
        if W is not None:
            ax.axhline(0.0, color="k", lw=0.8)
            ax.axhline(W, color="k", lw=0.8)
            ax.axhspan(0.0, TAU_MJ, color="0.6", alpha=0.3, label=f"tau {TAU_MJ:g} MJ")
            ax.axhspan(W - TAU_MJ, W, color="0.6", alpha=0.3)
        ax.set_ylabel(f"{c}: E [MJ]")
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7, ncol=3, loc="upper right")
    axs[-1, 0].set_xlabel("lap distance s [m]")
    axs[0, 0].set_title(f"C5.2.9: store energy over the lap, {SET} best-of, T2 model car",
                        fontsize=9)
    f.tight_layout()
    f.savefig(HERE / "soc_check_dc_validation.png", dpi=130)
    plt.close(f)

    keys = [k for k, r in cells.items() if r.get("best") is not None]
    if not keys:
        return
    x = np.arange(len(keys))
    wdt = 0.2
    f, ax = plt.subplots(figsize=(12, 4.4))
    vals = {n: np.array([cells[k]["best"][n] for k in keys])
            for n in ("e_min", "e_end", "deploy", "harvest")}
    for i, (n, col, lab) in enumerate((("e_min", "tab:gray", "min E"),
                                       ("e_end", "k", "E(L)"),
                                       ("deploy", "tab:red", "deploy"),
                                       ("harvest", "tab:green", "harvest"))):
        ax.bar(x + (i - 1.5) * wdt, vals[n], wdt, color=col, label=lab)
    ax.axhline(TAU_MJ, color="k", ls=":", lw=0.8, label=f"tau {TAU_MJ:g} MJ")
    ax.set_xticks(x, [f"{c}\n{w} {cap:g}" for c, w, cap in keys], fontsize=8)
    ax.set_ylabel("energy [MJ] (best-of)")
    ax.set_title(f"Where the C5.2.9 window sits against the lap's energy flow, {SET}",
                 fontsize=9)
    ax.legend(fontsize=7, ncol=5)
    ax.grid(alpha=0.3, axis="y")
    f.tight_layout()
    f.savefig(HERE / "soc_check_dc_engineering.png", dpi=130)
    plt.close(f)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("mode", choices=("plan", "report"))
    a = ap.parse_args()
    if a.mode == "plan":
        plan()
    else:
        report()


if __name__ == "__main__":
    main()