"""Crossover sweep, report: Suzuka L2 and Monza D2 along the bracket line.

Tier T2 (legal bound), qualifying, model car, 8.5 MJ, fixed-car wording. Reads the
cx_run laps; the frozen forecast supplies the endpoints (lambda 0 = slow world,
1 = fast world) and is not changed.

DEFINITIONS (as in the frozen forecast).
  L2(lam)  v_max(r27) - v_max(r26) [km/h]; v_max = whole-lap max of v of the best-of
           reference (ladder_w8). Resolution RES_PHI_KMH (0.6 km/h).
  D2(lam)  dT_EM(r27) - dT_EM(r26) [s]; dT_EM = T_ref - T_free, best-of laps
           (flatout_index). Resolution RES_T (35.2 ms).
  Best-of: the best lap over the starts the cx_run protocol required.
CROSSING RULE (registered before the report). A value within its resolution has no
sign ("zero within resolution"). A crossing is the interval between two neighbouring
RESOLVED points of opposite sign; unresolved points inside it are listed. A straight
line between those two points gives an estimate inside the interval, printed as an
estimate, never as the crossing.
PREDICTIONS (registered in cx_run before the solves): PL2, PD2.

RUN RECORD (run 1; data\\cx_report.txt).
  Suzuka L2 [km/h]: slow -1.767 | lam25 -0.286 (no sign) | lam50 +1.463 | lam75 +2.384
    | fast +10.562. Crossing: lambda in (0.00, 0.50), lam25 unresolved inside;
    straight-line estimate 0.274. v_max sits at s 306-324 m for r26 and 390-420 m
    for r27 at every lambda (r27 keeps accelerating 84-102 m further down the
    straight). L2 rises slowly to lam75, then by 8.2 km/h from lam75 to the fast end.
  Monza D2 [s]: slow -1.3310 | lam25 -0.8628 | lam50 -0.3377 | lam75 +0.0328 (no
    sign) | fast +0.3872. Crossing: lambda in (0.50, 1.00), lam75 unresolved inside;
    straight-line estimate 0.733. dT_EM r26 2.877 / 2.318 / 1.829, r27 2.014 / 1.980 /
    1.862: the r26 penalty shrinks faster along the line. At lam25 the r26 free lap
    beats the r27 free lap by 94 ms; from lam50 on, r27's is faster.
  PL2  PREDICTION MISSED: lam25 is within resolution (-0.286 km/h); lam50, lam75 PASS.
       The recorded counter-hint (QSS: r26 leads at lam25 and lam50) was right at
       lam25 and wrong at lam50.
  PD2  PASS.
  Disclosures: the unresolved L2 point (lam25) sits in the cell with the widest probe
  spread (173.8 ms); the unresolved D2 point (lam75) in a cell with spread 50.0 ms >
  RES_T. Both crossings are therefore read from resolved points only (the rule above),
  and each unresolved point is a best-of-8, not a certified optimum. Endpoints frozen,
  read only; T2 model car, fixed-car wording; Gate 1 / 2a / 2b disclosures apply.

Figures: 1. (inputs: Suzuka best-of v(s) with v_max marked,
Monza T_ref / T_free per set), 2. (L2, D2 along the line with
resolution bands and the crossing interval).
  .venv\\Scripts\\python -u scripts\\cx_report.py > data\\cx_report.txt 2>&1
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

UNITS = {"L2": "km/h", "D2": "s"}
PL2_WORLDS = ("lam25", "lam50", "lam75")
PD2_NEG_WORLDS, PD2_NOTPOS_WORLD = ("lam25", "lam50"), "lam75"


def resolution(metric):
    from ladder_w8 import RES_PHI_KMH
    from stresstest.hazard.flatout import RES_T_S
    return {"L2": RES_PHI_KMH, "D2": RES_T_S}[metric]


# ----------------------------------------------------------------- kernels ------
def sign(x, res):
    """+1 / -1 beyond the resolution, 0 within it (no sign)."""
    if x > res:
        return 1
    if x < -res:
        return -1
    return 0


def crossings(points, res):
    """points [(lam, value)]: every interval between neighbouring resolved points of
    opposite sign, as dict(lo, hi, inside, estimate)."""
    pts = sorted(points)
    resolved = [(lam, v) for lam, v in pts if sign(v, res) != 0]
    out = []
    for (la, va), (lb, vb) in zip(resolved, resolved[1:]):
        if sign(va, res) == sign(vb, res):
            continue
        inside = [lam for lam, v in pts if la < lam < lb]
        out.append(dict(lo=la, hi=lb, inside=inside,
                        estimate=float(la + (lb - la) * va / (va - vb))))
    return out


def l2_value(vmax26, vmax27):
    return float(vmax27 - vmax26)


def d2_value(ref26, free26, ref27, free27):
    return float((ref27 - free27) - (ref26 - free26))


def judge(values, res_l2, res_t):
    """values {(metric, world): value or None}. PL2, PD2: True / False / None."""
    l2 = [values.get(("L2", w)) for w in PL2_WORLDS]
    pl2 = None if any(v is None for v in l2) else all(v > res_l2 for v in l2)
    neg = [values.get(("D2", w)) for w in PD2_NEG_WORLDS]
    top = values.get(("D2", PD2_NOTPOS_WORLD))
    pd2 = (None if top is None or any(v is None for v in neg)
           else all(v < -res_t for v in neg) and top <= res_t)
    return dict(PL2=pl2, PD2=pd2)


# --------------------------------------------------------------------- io -------
def best_laps(circuit, world):
    """{(kind, stem): lap dict of the best-of lap}, probe, rows; None per item not DONE."""
    import cx_run as cx
    from dc_points import world_values
    files, mm = cx.read_cell(circuit, world, world_values(circuit, world))
    rows, probe = cx.cell_state(circuit, files, mm)
    fi = cx._set(circuit, world)
    out = {}
    for kind, stem, st, _, _, best in rows:
        if st != "DONE":
            out[(kind, stem)] = None
            continue
        folder, cap = cx.folder_cap(kind, stem)
        d = fi._load(fi.lap_file(folder, cap, best[0]))
        out[(kind, stem)] = dict(start=best[0], lap=float(d["lap"]),
                                 s=np.asarray(d["s"], float), v=np.asarray(d["v"], float))
    return out, probe, rows


def collect():
    import cx_run as cx
    from ladder_w8 import MS_TO_KMH
    from stresstest.world.circuits import LAMBDAS
    order = sorted(cx.order_now(), key=lambda k: (k[0], LAMBDAS[k[1]]))
    rows_frozen, _ = cx.frozen()
    cells, values = {}, {}
    for c, w in order:
        laps, probe, rows = best_laps(c, w)
        cells[(c, w)] = dict(laps=laps, probe=probe, rows=rows)
        m = cx.METRIC[c]
        if m == "L2":
            a, b = laps[("ref", "r26")], laps[("ref", "r27")]
            values[(m, w)] = (None if a is None or b is None else
                              l2_value(MS_TO_KMH * a["v"].max(), MS_TO_KMH * b["v"].max()))
        else:
            need = [laps[(k, s)] for k in ("ref", "free") for s in ("r26", "r27")]
            values[(m, w)] = (None if any(x is None for x in need) else
                              d2_value(laps[("ref", "r26")]["lap"], laps[("free", "r26")]["lap"],
                                       laps[("ref", "r27")]["lap"], laps[("free", "r27")]["lap"]))
    ends = {c: rows_frozen[(cx.METRIC[c], c)] for c in cx.CIRCUIT_ORDER}
    return cells, values, ends


def line_points(metric, circuit, values, ends):
    from stresstest.world.circuits import LAMBDAS
    slow, fast = ends[circuit]
    pts = [(0.0, slow), (1.0, fast)]
    pts += [(LAMBDAS[w], v) for (m, w), v in values.items() if m == metric and v is not None]
    return sorted(pts)


def pm(v):
    return "NOT JUDGED" if v is None else ("PASS" if v else "PREDICTION MISSED")


def report():
    import cx_run as cx
    from ladder_w8 import MS_TO_KMH
    from stresstest.world.circuits import LAMBDAS
    cells, values, ends = collect()
    print("=== crossover report (T2 model car, 8.5 MJ; endpoints = frozen rows) ===")
    for c in cx.CIRCUIT_ORDER:
        m = cx.METRIC[c]
        res = resolution(m)
        u = UNITS[m]
        print(f"\n--- {c}: {m} [{u}], resolution {res:.4g} {u} ---")
        if m == "L2":
            print(f"  {'world':6s} {'lam':>5s} {'probe':>12s} {'v_max r26':>10s} "
                  f"{'at s':>6s} {'v_max r27':>10s} {'at s':>6s} {'L2':>8s}  sign")
        else:
            print(f"  {'world':6s} {'lam':>5s} {'probe':>12s} {'ref r26':>8s} {'free r26':>8s} "
                  f"{'dT r26':>7s} {'ref r27':>8s} {'free r27':>8s} {'dT r27':>7s} "
                  f"{'D2':>8s}  sign")
        print(f"  {'slow':6s} {0.0:5.2f} {'(frozen)':>12s}  {m} {ends[c][0]:+.4f}  "
              f"sign {sign(ends[c][0], res):+d}")
        for w in sorted((w for (cc, w) in cells if cc == c), key=LAMBDAS.get):
            cell = cells[(c, w)]
            pv, pr = cell["probe"]
            ptxt = ("n/a" if pv is None else ("PASS" if pv else "FAIL")
                    + ("" if pr is None else f" {1e3 * pr:.1f}"))
            v = values[(m, w)]
            sg = "n/a" if v is None else f"{sign(v, res):+d}"
            L = cell["laps"]
            if m == "L2":
                def vm(x):
                    if x is None:
                        return f"{'n/a':>10s} {'':>6s}"
                    i = int(np.argmax(x["v"]))
                    return f"{MS_TO_KMH * x['v'][i]:10.2f} {x['s'][i]:6.0f}"
                print(f"  {w:6s} {LAMBDAS[w]:5.2f} {ptxt:>12s} {vm(L[('ref', 'r26')])} "
                      f"{vm(L[('ref', 'r27')])} "
                      f"{'n/a' if v is None else f'{v:+8.3f}':>8s}  {sg}")
            else:
                def lp(x):
                    return f"{'n/a':>8s}" if x is None else f"{x['lap']:8.3f}"

                def dt(a, b):
                    return f"{'n/a':>7s}" if a is None or b is None else f"{a['lap'] - b['lap']:7.3f}"
                print(f"  {w:6s} {LAMBDAS[w]:5.2f} {ptxt:>12s} {lp(L[('ref', 'r26')])} "
                      f"{lp(L[('free', 'r26')])} {dt(L[('ref', 'r26')], L[('free', 'r26')])} "
                      f"{lp(L[('ref', 'r27')])} {lp(L[('free', 'r27')])} "
                      f"{dt(L[('ref', 'r27')], L[('free', 'r27')])} "
                      f"{'n/a' if v is None else f'{v:+8.4f}':>8s}  {sg}")
        print(f"  {'fast':6s} {1.0:5.2f} {'(frozen)':>12s}  {m} {ends[c][1]:+.4f}  "
              f"sign {sign(ends[c][1], res):+d}")
        xs = crossings(line_points(m, c, values, ends), res)
        if not xs:
            print("  crossing: none between resolved points of opposite sign")
        for x in xs:
            ins = (", unresolved inside: " + ", ".join(f"{z:.2f}" for z in x["inside"])
                   if x["inside"] else "")
            print(f"  crossing: lambda in ({x['lo']:.2f}, {x['hi']:.2f}){ins}; "
                  f"straight-line estimate {x['estimate']:.3f} (an estimate, not the crossing)")
    res_l2, res_t = resolution("L2"), resolution("D2")
    j = judge(values, res_l2, res_t)
    print("\n=== predictions (registered in cx_run) ===")
    print(f"  PL2  L2 > +{res_l2:g} km/h at lam25, lam50, lam75: {pm(j['PL2'])}")
    print(f"  PD2  D2 < -{1e3 * res_t:.1f} ms at lam25, lam50; <= +{1e3 * res_t:.1f} ms at "
          f"lam75: {pm(j['PD2'])}")
    print("\n=== disclosures ===")
    for (c, w), cell in sorted(cells.items()):
        pv, pr = cell["probe"]
        if pv is False and pr is not None:
            over = " > RES_T" if pr > res_t else ""
            print(f"  {c} {w}: probe FAIL, r26 spread {1e3 * pr:.1f} ms{over}: both "
                  f"references are best-of-8, not certified optima")
    print("  Endpoints are the frozen rows, read only. Model car, T2: fixed-car wording.")
    print("  Gate 1 / 2a / 2b disclosures apply (as for every Phase 2 number).")
    draw(cells, values, ends)
    return cells, values, ends, j


def draw(cells, values, ends):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import cx_run as cx
    from ladder_w8 import MS_TO_KMH
    from stresstest.world.circuits import LAMBDAS
    sz = sorted((w for (c, w) in cells if c == "suzuka"), key=LAMBDAS.get)
    fig, axes = plt.subplots(len(sz) + 1, 1, figsize=(11, 3.2 * (len(sz) + 1)))
    for ax, w in zip(axes, sz):
        for stem, col in (("r26", "C0"), ("r27", "C3")):
            x = cells[("suzuka", w)]["laps"][("ref", stem)]
            if x is None:
                continue
            i = int(np.argmax(x["v"]))
            ax.plot(x["s"], MS_TO_KMH * x["v"], color=col, lw=0.9,
                    label=f"{stem} best-of '{x['start']}' {x['lap']:.3f} s")
            ax.plot(x["s"][i], MS_TO_KMH * x["v"][i], "v", color=col, ms=8)
        ax.set_ylabel("v [km/h]")
        ax.set_title(f"Suzuka {w}: best-of references, v_max marked "
                     f"(L2 {values.get(('L2', w), float('nan')):+.2f} km/h)", fontsize=9)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7, loc="lower right")
    axes[-2].set_xlabel("s [m]")
    ax = axes[-1]
    mz = sorted((w for (c, w) in cells if c == "monza"), key=LAMBDAS.get)
    lam = [LAMBDAS[w] for w in mz]
    for (kind, stem), mk, col in ((("ref", "r26"), "o-", "C0"), (("free", "r26"), "o--", "C0"),
                                  (("ref", "r27"), "s-", "C3"), (("free", "r27"), "s--", "C3")):
        y = [np.nan if cells[("monza", w)]["laps"][(kind, stem)] is None
             else cells[("monza", w)]["laps"][(kind, stem)]["lap"] for w in mz]
        ax.plot(lam, y, mk, color=col, label=f"{kind} {stem}")
    ax.set_xlabel("lambda (0 slow, 1 fast)")
    ax.set_ylabel("best-of lap [s]")
    ax.set_title("Monza: the four laps behind D2 (dT_EM = ref - free)", fontsize=9)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7)
    fig.suptitle("Crossover report, validation: the inputs of L2 and D2")
    fig.tight_layout()
    fig.savefig(HERE / "cx_report_validation.png", dpi=130)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    for ax, c in zip(axes, cx.CIRCUIT_ORDER):
        m = cx.METRIC[c]
        res = resolution(m)
        pts = line_points(m, c, values, ends)
        xl = np.array([p[0] for p in pts])
        yl = np.array([p[1] for p in pts])
        ax.axhspan(-res, res, color="0.85", label=f"within resolution (+-{res:.3g})")
        ax.axhline(0.0, color="k", lw=0.6)
        ax.plot(xl, yl, ":", color="0.4", lw=0.8)
        end = np.isin(xl, (0.0, 1.0))
        ax.plot(xl[end], yl[end], "o", mfc="none", color="C1", ms=8, label="frozen endpoints")
        ax.plot(xl[~end], yl[~end], "o", color="C1", ms=7, label="lambda worlds")
        for x in crossings(pts, res):
            ax.axvspan(x["lo"], x["hi"], color="C2", alpha=0.12, label="crossing interval")
            ax.axvline(x["estimate"], color="C2", ls="--", lw=0.9,
                       label=f"straight-line estimate {x['estimate']:.3f}")
        ax.set_xlabel("lambda (0 = slow world, 1 = fast world)")
        ax.set_ylabel(f"{m} [{UNITS[m]}]")
        ax.set_title(f"{c}: {m} along the bracket line (8.5 MJ)")
        ax.set_xlim(-0.05, 1.05)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.suptitle("Crossover report, engineering: where the r26 -> r27 sign flips "
                 "(T2 model car); dotted line is a guide, not a model")
    fig.tight_layout()
    fig.savefig(HERE / "cx_report_engineering.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    report()