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

The block above is the v19 design (one Suzuka world, base / pert from step 5e).

v20 (decision 34 (a), registered 2 Dec 2026 BEFORE the run). The car changed (C5.2.8
ii, NTM 46 kg, both circuits bracketed, decision 33 (b)), so sigma is re-measured on
it. R26, Suzuka, BOTH bracket worlds (fast q_d 0.4798 / slow 0.9347), ds 6, the same
K = 8 starts per cap, all 8 solved here (no v20 step-5e laps exist). The starts are
the ladder's 8-start set (ladder_w8.STARTS_K8, same names, same folder), so the R26
references of the Suzuka ladder come out of this run.
dT rule (decision 27, held for every set, circuit and world):
    dT = 2 x min over caps AND worlds of sigma          (common_dt below)
Registered checks / predictions (per world unless stated):
  N1  all 16 solves succeed (8 starts x 2 caps)
  N2  sigma(8.5 MJ) in [2, 40] ms; sigma(4 MJ) in [1, 20] ms (the v19 bands, kept;
      v19 measured 34.7 / 12.4 ms)
  N3  best-of-2 (base, pert) - best-of-K <= 2 sigma, each cap
  N4  max speed spread across the K laps >= 10 km/h, each cap
  W1  (check, both worlds) the two worlds' sigma agree within a factor of 2 per cap
      (0.5 <= sigma_fast / sigma_slow <= 2). FAIL -> recorded; dT still follows the
      rule (min), and the spread between worlds is disclosed with it
  D1  (prediction) the v20 dT is within a factor of 2 of v19's 24.9 ms: [12.5, 50] ms

Run (repo root), one world per terminal:
  .venv\\Scripts\\python -u scripts\\noise_floor.py run --world fast > data\\noise_floor_fast_run.txt 2>&1
  .venv\\Scripts\\python -u scripts\\noise_floor.py run --world slow > data\\noise_floor_slow_run.txt 2>&1
  .venv\\Scripts\\python scripts\\noise_floor.py report > data\\noise_floor_report.txt 2>&1
  (report with no --world: both worlds, then W1, the common dT and D1)
v19 commands (no world): noise_floor.py run / report.

v20 RUN RECORD (2 Dec 2026; data/noise_floor_{fast,slow}_run.txt, noise_floor_report.txt)
  32 / 32 solves Solved_To_Acceptable_Level, eps 0.18, harvest at the cap.
  fast (q_d 0.4798): 8.5 MJ best 90.226 s (pert), sigma 0.7 ms, range 1.9 ms;
    4 MJ best 91.912 s (pert), sigma 1.1 ms, range 3.0 ms; largest speed spread
    1.0 / 1.4 km/h (s ~1518 / ~5060 m). 8-14 min per solve (22 max).
  slow (q_d 0.9347): 8.5 MJ best 95.289 s (pert6), sigma 55.3 ms, range 144.8 ms,
    laps in clusters at about +0-4, +25-32, +104 and +145 ms; 4 MJ best 97.320 s
    (pert6), sigma 11.6 ms, range 28.6 ms; largest speed spread 34.8 / 15.4 km/h
    (s ~2070 / ~1950 m). 11-30 min per solve.
  N1 PASS both worlds. N2: fast 8.5 PREDICTION MISSED (below the band), fast 4
    PASS, slow 8.5 PREDICTION MISSED (above), slow 4 PASS. N3: PASS except slow 4 MJ
    PREDICTION MISSED (26.6 > 23.3 ms). N4: fast PREDICTION MISSED both caps, slow
    PASS both. W1 FAIL both caps (sigma ratio 0.01 / 0.10). Rule result: dT = 2 x
    0.7 = 1.4 ms; D1 PREDICTION MISSED.
  Reading: the fast world has ONE optimum (the solver repeats to ~1 ms); the slow
    world has several distinct local optima (different energy strategies), within a
    cluster a few ms apart. The registered min rule assumed similar sigma in both
    worlds; W1 shows it is not, and 1.4 ms would sit inside the slow world's
    between-basin gaps.

DECISION 35 (c), locked 2 Dec 2026 after W1 FAILED: dT is a DECLARED constant, the
  v19 value 24.9 ms (DT_DECLARED_S), held for every set, circuit and world (decision
  27). Not chosen from this run's numbers. Disclosed with every v20 result:
  - the noise-derived rule (decision 34 (a)) failed W1, so dT is declared, not measured;
  - it is above the within-cluster noise in both worlds (~1-7 ms);
  - slow world, 8.5 MJ: the nearest alternative optima (+25-32 ms) sit at the budget
    edge, so spreads there depend on which basins the escalation finds: flagged
    REFERENCE-SENSITIVE in the Step 5 reports.
  common_dt() below still computes the measured rule, kept for the record.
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
CIRCUIT = "suzuka"            # decision 27: the tolerance is measured at Suzuka (R26)
W1_RATIO = 2.0                # W1: sigma_fast / sigma_slow within [1/2, 2] per cap
D1_BAND_S = (0.0125, 0.050)   # D1: v20 dT within a factor 2 of v19's 24.9 ms
DT_DECLARED_S = 0.0249        # s; DECLARED (decision 35 (c)): v19's 2 x 12.45 ms, held
WORLD = None                  # set by main() / use_world()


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


def use_world(world):
    """Point mesh_convergence at one Suzuka world's R26 folder (v20)."""
    global WORLD
    from stresstest.rulebook.loader import load_rulebook
    from plot_gate1_qss import RULE_VERSION
    WORLD = world
    mc.VERSION = load_rulebook(RULE_VERSION).name
    mc.OUT = mc.results_dir(mc.VERSION, CIRCUIT, world)


def common_dt(caps):
    """Decision 27 / 34 (a): dT = 2 x min over caps and Suzuka worlds of sigma [s].
    Returns (dT, {(world, cap): sigma}). Restores mc.OUT, mc.VERSION and WORLD."""
    global WORLD
    from stresstest.world.circuits import WORLDS
    old = (mc.OUT, mc.VERSION, WORLD)
    sig = {}
    try:
        for w in WORLDS:
            use_world(w)
            for rc in caps:
                sig[(w, rc)] = lap_sigma(rc)[0]
    finally:
        mc.OUT, mc.VERSION, WORLD = old
    return 2.0 * min(sig.values()), sig


def run(caps, force):
    """v20: all K starts per cap in the current world (base and pert included)."""
    todo = [(rc, st) for rc in caps for st in STARTS
            if not mc.stamped_exists(mc._fname(DS, rc, st)) or force]
    if not todo:
        print("nothing to run (all results present; --force to redo)")
        return
    ctx = mc.setup(None, CIRCUIT, WORLD)
    for rc, st in todo:
        mc.solve_one(ctx, DS, rc, st)


def report(caps):
    print(f"=== noise floor ({mc.VERSION}, {CIRCUIT} world {WORLD}, ds {DS:g} m, "
          f"K = {K} starts per cap) ===")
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
    n_all = sum(len(laps[rc]) for rc in caps)
    print(f"N1 solves ok {n_all}/{K * len(caps)}: {pred(n_all == K * len(caps))}")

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
    return out


def report_all(caps):
    """Both Suzuka worlds, then W1, the common dT and D1."""
    from stresstest.world.circuits import WORLDS
    res = {}
    for w in WORLDS:
        use_world(w)
        print()
        res[w] = report(caps)
    print("\n=== v20 tolerance (decision 34 (a)) ===")
    ok_all = True
    for rc in caps:
        sf, ss = (res[w].get(rc, {}).get("sig") for w in WORLDS)
        if sf is None or ss is None:
            print(f"W1 [{rc:g}]: n/a (a world has < 3 laps)")
            ok_all = False
            continue
        r = sf / ss
        ok = 1.0 / W1_RATIO <= r <= W1_RATIO
        ok_all &= ok
        print(f"W1 [{rc:g}] sigma fast {sf*1e3:.1f} / slow {ss*1e3:.1f} ms = {r:.2f} in "
              f"[{1/W1_RATIO:.1f}, {W1_RATIO:.0f}]: {'PASS' if ok else 'FAIL'}")
    try:
        dt, sig = common_dt(caps)
    except ValueError as e:
        print(f"common dT: not available ({e})")
        return
    w_min, c_min = min(sig, key=sig.get)
    print(f">>> dT = 2 x min sigma = {dt*1e3:.1f} ms (min at world {w_min}, {c_min:g} MJ)")
    lo, hi = D1_BAND_S
    print(f"D1 dT {dt*1e3:.1f} ms in [{lo*1e3:.1f}, {hi*1e3:.0f}] ms: "
          f"{pred(lo <= dt <= hi)}")
    print(f">>> dT USED (decision 35 (c), declared): {DT_DECLARED_S*1e3:.1f} ms; the "
          f"measured rule above is kept for the record")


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
        ax.set_title(f"{mc.VERSION} {CIRCUIT} {WORLD} {rc:g} MJ, ds {DS:g} m: "
                     f"best {o['t'][0]:.3f} s")
        ax.grid(alpha=0.3)
        ax.legend(loc="upper left", fontsize=8)
    figA.suptitle("Noise floor (validation): lap time per warm start, sorted")
    figA.tight_layout()
    fa = HERE / f"noise_floor_{CIRCUIT}_{WORLD}_validation.png"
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
    fb = HERE / f"noise_floor_{CIRCUIT}_{WORLD}_engineering.png"
    figB.savefig(fb, dpi=130)
    print(f"figures: {fa.name}, {fb.name} in scripts/")


def main():
    from stresstest.rulebook.loader import load_rulebook
    from plot_gate1_qss import RULE_VERSION
    from collocate_gate1 import energy_rules
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("run", "report"))
    ap.add_argument("--force", action="store_true", help="redo the seeded starts")
    ap.add_argument("--world", default=None, help="Suzuka bracket world: fast | slow "
                    "(run: required; report: omit for both worlds + the common dT)")
    a = ap.parse_args()
    rules = energy_rules(load_rulebook(RULE_VERSION))
    caps = rules["recharge_caps"]
    for rc in caps:
        if rc not in SIGMA_BAND_S:
            ap.error(f"no pre-registered N2 band for cap {rc:g} MJ")
    if a.world is None:
        if a.mode == "run":
            ap.error("run one world per terminal: --world fast | slow")
        report_all(caps)
        return
    use_world(a.world)
    print(f"[{mc.VERSION}] results folder: {mc.OUT}  caps {caps} MJ")
    if a.mode == "run":
        run(caps, a.force)
    else:
        report(caps)


if __name__ == "__main__":
    main()