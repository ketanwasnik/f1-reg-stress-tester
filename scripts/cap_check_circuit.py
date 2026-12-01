"""Is the 8.5 MJ recharge cap reachable at a second circuit? (decision 29b's measurement)

Decision 29 / 29b: before choosing Monza's recharge caps, measure whether the C5.2.10
8.5 MJ per-lap limit even binds there (Rule 4). C5.2.10 i lets the FIA cut the limit
to 7 MJ "where ... the maximum possible energy harvested per lap attributable under
braking and in partial load is no more than 7MJ"; Monza 2026 Q ran a reported 5 MJ
(press, PUBLIC). If T2 cannot harvest 8.5 MJ at Monza, the 8.5 MJ cap is slack and an
"8.5 MJ" Monza lap is an uncapped lap.

What runs: ONE R26 T2 reference solve per Monza bracket world (decision 29g: 'fast' =
q_lo, mu x1.1; 'slow' = q_hi, mu x0.9), ds 6, start 'base', cap 8.5 MJ, via
mesh_convergence.setup / solve_one -- the same files the ladder runner will reuse as
its first reference start (data/mesh_conv/monza/<world>/R26-<FORM>/ds6_r8.5_base.npz).
Resumable: an existing lap is not re-solved. Suzuka control: the R26 8.5 MJ laps
ALREADY on disk (every saved ds-6 start), no solve.

The collocation reports harvest_mj (= int max(-P_k, 0) / (1000 v) ds) and
recharge_shadow_s_per_mj (the shadow price of the C5.2.10 constraint: lap time saved per
extra MJ of allowance; > 0 when the cap binds, ~0 when slack).

PRE-REGISTERD
  BINDING iff shadow > SHADOW_EPS (0.001 s/MJ) AND harvest >= cap - HARV_TOL (0.05 MJ)
  C1  harvest integrated from the saved P_k(s) matches the solver's harvest within
      C1_TOL (0.1 MJ: trapezoid vs the solver's Simpson + smooth max)
  P-B Monza: 8.5 MJ NOT binding in either world
  P-S Suzuka control: 8.5 MJ binding on the best-of lap

FIGURES
  cap_check_<key>_validation.png   T2 v(s) of each world's 8.5 MJ lap
  cap_check_<key>_engineering.png  cumulative harvest vs s, each world + Suzuka, with
                                   the 8.5 MJ cap

RUN RECORD: R26, ds 6, 'base', 8.5 MJ. Both Solve_Succeeded (cv 4e-8).
  Monza fast (q_d 0.3518, mu 1.823): lap 75.122 s, harvest 4.414 MJ, shadow 0.000
     (777 iterations, 32.1 min)
  Monza slow (q_d 0.4163, mu 1.491): lap 79.030 s, harvest 6.838 MJ, shadow 0.000
     (169 iterations, 6.7 min)
  Suzuka control, 8 laps on disk: harvest 8.499-8.501 MJ, shadow 0.118-0.194 s/MJ;
     best-of pert1 92.992 s binding.
P-B PASS (not binding in either Monza world), P-S PASS, C1 PASS (integrated = solver).
Reading. A zero shadow price means extra allowance buys no lap time: at Monza an
"8.5 MJ" lap is an UNCAPPED lap (not "cannot harvest more": the lap-time-optimal car
does not choose to). The fast world harvests less (faster corner minima, less braking
energy). Both worlds' optimal harvest is below 7 MJ -- the same direction as the FIA's
C5.2.10 i reduction for Monza, but a different quantity (FIA: maximum possible
harvest; here: lap-time-optimal harvest). Not a validation.
Realism note (recorded, not judged): these T2 laps are 2.8-6.7 s FASTER than the
measured pole 81.786 s (Suzuka's T2 is slower than measured). Expected direction: the
measured lap ran under a reported 5 MJ cap with deploy held to the line; these are
effectively uncapped. Monza realism (build step 4) stays open.
These two laps are the first 8.5 MJ reference starts of the Monza ladder (same files).
CORRECTION (26 Nov 2026, from the ladder's K = 8 starts and grid_check_circuit.py): the
fast world's 'base' lap above (75.122 s) is a slow LOCAL optimum; the best-of R26 fast
8.5 MJ lap is 74.203 s with harvest 5.44 MJ (shadow 0 in every start). The conclusion
stands (8.5 MJ slack in both worlds); the fast-world optimal harvest is 5.44, not 4.41
MJ, so a 5 MJ cap WOULD bind in the fast world too. Lesson: a single start is not the
optimum -- read caps off the best-of.

Run
  .venv\\Scripts\\python -u scripts\\cap_check_circuit.py run    > data\\cap_check_run.txt 2>&1
  .venv\\Scripts\\python scripts\\cap_check_circuit.py report     > data\\cap_check_report.txt 2>&1
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mesh_convergence as mc                                          # noqa: E402

from stresstest.world.circuits import WORLDS                          # noqa: E402

HERE = Path(__file__).resolve().parent
KEY = "monza"
VERSION_STEM, VERSION = "r26", "R26"
DS, CAP, START = 6.0, 8.5, "base"
SHADOW_EPS = 1e-3
HARV_TOL = 0.05
C1_TOL = 0.1


# ----------------------------------------------------------------- kernel -------
def cumulative_harvest(s, v, p_k):
    """Cumulative harvest [MJ] along s: trapezoid of max(-P_k, 0) / (1000 v)."""
    s, v, p_k = (np.asarray(x, float) for x in (s, v, p_k))
    g = np.maximum(-p_k, 0.0) / (1000.0 * v)
    return np.concatenate(([0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(s))))


def binding(harvest, shadow, cap):
    return bool(shadow > SHADOW_EPS and harvest >= cap - HARV_TOL)


# ----------------------------------------------------------------- driver -------
def lap_file(world):
    return mc.results_dir(VERSION, KEY, world) / f"ds{DS:g}_r{CAP:g}_{START}.npz"


def run():
    for w in WORLDS:
        f = lap_file(w)
        if mc.stamped_exists(f):
            print(f"--- {KEY}/{w}: {f.name} on disk, not re-solved", flush=True)
            continue
        mc.OUT = mc.results_dir(VERSION, KEY, w)
        mc.OUT.mkdir(parents=True, exist_ok=True)
        ctx = mc.setup(VERSION_STEM, KEY, w)
        mc.solve_one(ctx, DS, CAP, START)


def load(f):
    from stresstest.physics.setup_stamp import check_stamp
    d = dict(np.load(f, allow_pickle=False))
    check_stamp(d, f.name)                # a stale lap raises
    if bool(d["failed"]):
        return dict(failed=True, name=f.name)
    cum = cumulative_harvest(d["s"], d["v"], d["p_k"])
    return dict(failed=False, name=f.name, success=bool(d["success"]), lap=float(d["lap"]),
                harvest=float(d["harvest"]), shadow=float(d["shadow"]), s=d["s"],
                v=d["v"], cum=cum)


def collect():
    out = {}
    for w in WORLDS:
        f = lap_file(w)
        out[w] = load(f) if f.exists() else None
    sz = {}
    for f in sorted(mc.results_dir(VERSION).glob(f"ds{DS:g}_r{CAP:g}_*.npz")):
        d = load(f)
        if not d["failed"] and d["success"]:
            sz[f.stem.split("_")[-1]] = d
    best = min(sz, key=lambda k: sz[k]["lap"]) if sz else None
    return out, sz, best


def tag(ok, pred=True):
    return "PASS" if ok else ("PREDICTION MISSED" if pred else "FAIL")


def report(out, sz, best):
    print(f"=== recharge cap check: {CAP:g} MJ, {VERSION}, ds {DS:g}, start '{START}' "
          f"(decision 29b measurement) ===")
    ok_c1, nb = True, []
    for w, d in out.items():
        if d is None:
            print(f"--- Monza/{w}: no lap yet (run first)")
            nb.append(None)
            continue
        if d["failed"]:
            print(f"--- Monza/{w}: solve FAILED ({d['name']})")
            nb.append(None)
            continue
        c1 = abs(d["cum"][-1] - d["harvest"]) <= C1_TOL
        ok_c1 &= c1
        b = binding(d["harvest"], d["shadow"], CAP)
        nb.append(not b)
        print(f"--- Monza/{w}: lap {d['lap']:.3f} s (success {d['success']}), harvest "
              f"{d['harvest']:.3f} MJ, shadow {d['shadow']:.4f} s/MJ -> "
              f"{'BINDING' if b else 'NOT binding'}; integrated {d['cum'][-1]:.3f} MJ "
              f"(C1 {tag(c1, False)})")
    if sz:
        print(f"--- Suzuka control (R26 {CAP:g} MJ laps on disk): " + ", ".join(
            f"{k}: harvest {d['harvest']:.3f}, shadow {d['shadow']:.4f}" for k, d in sz.items()))
        db = sz[best]
        bs = binding(db["harvest"], db["shadow"], CAP)
        print(f"P-S Suzuka best-of ({best}, {db['lap']:.3f} s) binding : {tag(bs)}")
    else:
        print("--- Suzuka control: no R26 8.5 MJ ds-6 laps found on disk")
    print(f"C1 harvest consistency (Monza laps)        : {tag(ok_c1, False)}")
    if all(x is not None for x in nb):
        print(f"P-B Monza 8.5 MJ NOT binding in either world : {tag(all(nb))}")


def make_figures(out, sz, best):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(11, 4.2))
    for w, d in out.items():
        if d and not d["failed"]:
            ax.plot(d["s"], d["v"] * 3.6, lw=1.1, label=f"Monza {w}: {d['lap']:.3f} s")
    ax.set_xlabel("lap distance s [m]")
    ax.set_ylabel("T2 speed [km/h]")
    ax.set_title(f"Monza {VERSION} T2 reference laps at {CAP:g} MJ (ds {DS:g}, start {START})")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(HERE / f"cap_check_{KEY}_validation.png", dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(11, 4.2))
    for w, d in out.items():
        if d and not d["failed"]:
            ax.plot(d["s"] / d["s"][-1], d["cum"], lw=1.4,
                    label=f"Monza {w}: {d['harvest']:.2f} MJ, shadow {d['shadow']:.3f}")
    if best:
        db = sz[best]
        ax.plot(db["s"] / db["s"][-1], db["cum"], "k--", lw=1.0,
                label=f"Suzuka best-of ({best}): {db['harvest']:.2f} MJ, shadow {db['shadow']:.3f}")
    ax.axhline(CAP, color="tab:red", lw=1, label=f"C5.2.10 cap {CAP:g} MJ")
    ax.set_xlabel("fraction of the lap")
    ax.set_ylabel("cumulative harvest [MJ]")
    ax.set_title("Where the lap harvests, and whether it reaches the cap")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(HERE / f"cap_check_{KEY}_engineering.png", dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmd", choices=("run", "report"))
    a = ap.parse_args()
    if a.cmd == "run":
        run()
    out, sz, best = collect()
    report(out, sz, best)
    make_figures(out, sz, best)
    print(f"\nfigures: scripts/cap_check_{KEY}_{{validation,engineering}}.png")


if __name__ == "__main__":
    main()