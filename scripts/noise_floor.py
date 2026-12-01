"""Solver-noise floor of the collocation lap at the envelope mesh (ds 6): K seeded
starts per recharge cap, and the best-of-K reference both D-A outputs use.

Why: D-A decision 2a sets the envelope budget dT = 2 sigma per cap, sigma being the
spread of local optima the solver lands on from different warm starts. Step 5e
estimated sigma from TWO starts (base, pert) and took the max over three meshes; after
the C5.2.21 harvest fix that estimate moved 80 -> 10 ms (8.5 MJ) and 16 -> 35 ms (4 MJ),
the two caps swapped order, and both values came from the coarse ds-10 pairs. A range
of two samples is too unstable to set a budget, so sigma is measured here at the mesh
the envelope runs on, from K = 8 starts per cap.

Sample (pre-registered, Rule 25): base (three-pass warm start), pert (seed 0, from 5e)
and pert1..pert6 (seeds 1..6); every perturbed start is v_warm * (1 + 0.02 n(s)), n
smooth periodic seeded noise with a 100 m correlation length (mesh_convergence:
PERTURB_AMP, PERTURB_LEN_M, smooth_periodic_noise). Solves are mesh_convergence.solve_one,
saved beside the 5e laps (data/mesh_conv/<VERSION>-<MODEL_FORM>/ds6_r{cap}_pertK.npz).

Statistics (pre-registered): sigma := sample standard deviation (ddof = 1) of the K
lap times per cap; dT = 2 sigma (D-A 2a). The distribution of local optima is one-sided
(no start can beat the global optimum), so the range and median - best are reported
beside sigma. The reference for both outputs is the best-of-K lap (mesh_convergence.
load_best, used by the H1 and window drivers).

A-priori, registered before the run:
  N1  all 12 new solves succeed
  N2  sigma(8.5 MJ) in [2, 40] ms; sigma(4 MJ) in [1, 20] ms   (ds-6 pairs: 3 / 1 ms;
      the 5e ds-4 pair at 8.5 MJ was 61 ms before the fix -> wide bands)
  N3  best-of-2 (base, pert) - best-of-K <= 2 sigma, each cap
  N4  max over s of the speed spread across the K laps >= 10 km/h, each cap (5e saw
      +-20 km/h at a straight end within ~60 ms)

Two modes:
  run    : solve every missing seeded start at ds 6 (resumable; one .npz per solve)
  report : judge N1-N4, print sigma / dT / reference per cap, write Figure A
           (validation: lap time per start with best-of-K and +-2 sigma) and Figure B
           (engineering: speed spread across the K laps along the lap) into scripts/.

Run:
  .venv\\Scripts\\python -u scripts\\noise_floor.py run > data\\noise_floor_run.txt 2>&1
  .venv\\Scripts\\python scripts\\noise_floor.py report > data\\noise_floor_report.txt 2>&1
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import mesh_convergence as mc  # noqa: E402

DS = 6.0                                     # m; the envelope / sweep mesh (v12)
NEW_SEEDS = (1, 2, 3, 4, 5, 6)               # pre-registered; seed 0 = 5e "pert"
STARTS = ("base", "pert") + tuple(f"pert{k}" for k in NEW_SEEDS)
K = len(STARTS)
SIGMA_BAND_S = {8.5: (0.002, 0.040), 4.0: (0.001, 0.020)}   # N2
SPREAD_MIN_KMH = 10.0                                         # N4
MS_TO_KMH = 3.6


def pred(flag):
    return "PASS" if flag else "PREDICTION MISSED (recorded)"


def lap_sigma(cap):
    """sigma (sample sd, ddof 1) of the comparable ds-6 lap times over STARTS for one
    cap, and the laps it was computed from -- the pre-registered statistic (module
    docstring). Shared with envelope_run.py, which sets dT = 2 sigma from it.
    Needs mc.OUT set to the results folder."""
    laps = {}
    for st in STARTS:
        d = mc._load(DS, cap, st)
        if mc._ok(d):
            laps[st] = float(d["lap"])
    if len(laps) < 3:
        raise ValueError(f"{cap:g} MJ: {len(laps)} comparable laps -- sigma needs >= 3")
    return float(np.std(np.array(list(laps.values())), ddof=1)), laps


def run(caps, force):
    todo = [(rc, st) for rc in caps for st in STARTS[2:]
            if not mc.stamped_exists(mc._fname(DS, rc, st)) or force]
    for rc in caps:                      # base / pert come from 5e, never re-solved here
        for st in STARTS[:2]:
            if not mc.stamped_exists(mc._fname(DS, rc, st)):
                print(f"missing 5e start ds{DS:g} {rc:g} MJ {st}: run mesh_convergence "
                      f"--ds {DS:g} first")
                return
    if not todo:
        print("nothing to run (all results present; --force to redo)")
        return
    ctx = mc.setup()
    for rc, st in todo:
        mc.solve_one(ctx, DS, rc, st)


def report(caps):
    print(f"=== noise floor ({mc.VERSION}, ds {DS:g} m, K = {K} starts per cap) ===")
    laps, prof = {}, {}
    n_new_ok, n_new = 0, 0
    for rc in caps:
        laps[rc], prof[rc] = {}, {}
        for st in STARTS:
            d = mc._load(DS, rc, st)
            new = st not in ("base", "pert")
            n_new += new
            if not mc._ok(d):
                why = ("not run" if d is None else "FAILED" if d["failed"]
                       else "not comparable / not success")
                print(f"   {rc:4g} MJ {st:>6}: {why}")
                continue
            n_new_ok += new
            laps[rc][st] = float(d["lap"])
            prof[rc][st] = (d["s"], d["v"])
    print(f"N1 new solves ok {n_new_ok}/{n_new}: {pred(n_new_ok == n_new)}")

    out = {}
    for rc in caps:
        T = laps[rc]
        if len(T) < 3:
            print(f"   {rc:g} MJ: {len(T)} laps -- sigma needs >= 3")
            continue
        names = sorted(T, key=T.get)
        t = np.array([T[n] for n in names])
        sig = lap_sigma(rc)[0]
        best2 = min(T[n] for n in ("base", "pert") if n in T)
        print(f"--- {rc:g} MJ: {len(t)} laps ---")
        for n in names:
            print(f"   {n:>6}  {T[n]:9.3f} s  (+{(T[n]-t[0])*1e3:5.1f} ms)")
        print(f"   sigma (sd, ddof 1) {sig*1e3:.1f} ms; range {(t[-1]-t[0])*1e3:.1f} ms; "
              f"median - best {(np.median(t)-t[0])*1e3:.1f} ms")
        print(f"   dT = 2 sigma = {2*sig*1e3:.1f} ms;  reference = best-of-{len(t)} "
              f"{t[0]:.3f} s ({names[0]})")
        lo, hi = SIGMA_BAND_S[rc]
        print(f"N2 [{rc:g}] sigma {sig*1e3:.1f} ms in [{lo*1e3:.0f}, {hi*1e3:.0f}]: "
              f"{pred(lo <= sig <= hi)}")
        gain = best2 - t[0]
        print(f"N3 [{rc:g}] best-of-2 - best-of-K {gain*1e3:.1f} ms <= 2 sigma "
              f"{2*sig*1e3:.1f} ms: {pred(gain <= 2 * sig)}")
        s0 = prof[rc][names[0]][0]
        V = np.array([np.interp(s0, *prof[rc][n]) for n in names]) * MS_TO_KMH
        spread = V.max(axis=0) - V.min(axis=0)
        i = int(np.argmax(spread))
        print(f"N4 [{rc:g}] max speed spread {spread[i]:.1f} km/h at s = {s0[i]:.0f} m "
              f"(>= {SPREAD_MIN_KMH:.0f}): {pred(spread[i] >= SPREAD_MIN_KMH)}")
        out[rc] = dict(names=names, t=t, sig=sig, s=s0, spread=spread)
    make_figures(out)


def make_figures(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if not out:
        print("no cap with >= 3 laps -- figures skipped")
        return
    caps = list(out)
    figA, axs = plt.subplots(1, len(caps), figsize=(5.5 * len(caps), 4.2), squeeze=False)
    for ax, rc in zip(axs[0], caps):
        o = out[rc]
        dt_ms = (o["t"] - o["t"][0]) * 1e3
        ax.plot(range(len(dt_ms)), dt_ms, "o", color="tab:blue")
        ax.axhspan(0.0, 2 * o["sig"] * 1e3, color="tab:orange", alpha=0.2,
                   label=f"best-of-K + 2$\\sigma$ = {2*o['sig']*1e3:.1f} ms")
        ax.set_xticks(range(len(dt_ms)))
        ax.set_xticklabels(o["names"], rotation=45, ha="right")
        ax.set_ylabel("lap time - best-of-K [ms]")
        ax.set_title(f"{mc.VERSION} {rc:g} MJ, ds {DS:g} m: best {o['t'][0]:.3f} s")
        ax.grid(alpha=0.3)
        ax.legend(loc="upper left", fontsize=8)
    figA.suptitle("Noise floor (validation): lap time per warm start, sorted")
    figA.tight_layout()
    fa = HERE / "noise_floor_validation.png"
    figA.savefig(fa, dpi=130)

    figB, ax = plt.subplots(figsize=(11, 4.2))
    for rc in caps:
        o = out[rc]
        ax.plot(o["s"], o["spread"], lw=1.0, label=f"{rc:g} MJ (K = {len(o['t'])})")
    ax.axhline(SPREAD_MIN_KMH, color="k", ls=":", lw=0.8,
               label=f"N4 threshold {SPREAD_MIN_KMH:.0f} km/h")
    ax.set_xlabel("lap distance s [m]")
    ax.set_ylabel("max - min speed over starts [km/h]")
    ax.set_title("Reference non-uniqueness (engineering): where near-equal laps differ")
    ax.set_xlim(o["s"][0], o["s"][-1])
    ax.set_ylim(bottom=0.0)
    ax.grid(alpha=0.3)
    ax.legend(loc="upper right", fontsize=8)
    figB.tight_layout()
    fb = HERE / "noise_floor_engineering.png"
    figB.savefig(fb, dpi=130)
    print(f"figures: {fa.name}, {fb.name} in scripts/")


def main():
    from stresstest.rulebook.loader import load_rulebook
    from plot_gate1_qss import RULE_VERSION
    from collocate_gate1 import energy_rules
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("run", "report"))
    ap.add_argument("--force", action="store_true", help="redo the seeded starts")
    a = ap.parse_args()
    rules = energy_rules(load_rulebook(RULE_VERSION))
    mc.VERSION = rules["version"]
    mc.OUT = mc.results_dir(mc.VERSION)
    caps = rules["recharge_caps"]
    for rc in caps:
        if rc not in SIGMA_BAND_S:
            ap.error(f"no pre-registered N2 band for cap {rc:g} MJ")
    print(f"[{mc.VERSION}] results folder: {mc.OUT}  caps {caps} MJ")
    if a.mode == "run":
        run(caps, a.force)
    else:
        report(caps)


if __name__ == "__main__":
    main()