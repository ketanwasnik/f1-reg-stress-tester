"""Regression check for the extended cap-table grid (decision 29h, check G1).

Decision 29h (a): Monza's cap tables extend from 100 to 120 m/s on the SAME grid step
(collocate_gate1.cap_grid; world/circuits.py v_grid_hi), because the R27 three-pass
reaches 406.7 km/h there and every R27 reference failed (Maximum_Iterations_Exceeded)
on the 100 m/s grid. The R26 half of the Monza ladder (both worlds) was solved on the
100 m/s grid. G1 decides whether it can be kept: ONE R26 reference (world fast, 8.5
MJ, start 'base') re-solved on the 120 m/s grid must reproduce the existing lap.

Why it should (a-priori): R26 Monza speeds stay below the R26 deploy cut-off (345
km/h = 95.8 m/s < 100); every grid point below 100 m/s is unchanged; the CasADi
b-spline through the points changes only near the old end of the grid, outside the
speeds the R26 lap uses.

Writes to data/mesh_conv/monza/fast/R26-<FORM>/grid120_check/ -- never over the
existing lap. Rule version: R26.

PRE-REGISTERED (Rules 13, 25)
  G1  |lap(120 grid) - lap(100 grid)| <= G1_LAP_S (1 ms) and |harvest difference|
      <= G1_HARV_MJ (0.01 MJ) and max |v difference| over the lap <= G1_V_KMH (0.1 km/h)
  C1  both solves successful and on the current force model
FIGURES (Rule 14; scripts/, never committed)
  grid_check_validation.png   v(s) of both laps
  grid_check_engineering.png  v(120) - v(100) along the lap

RUN RECORD C1 PASS. 120-grid 'base': lap 74.2034 s (150 iterations, 4.8 min), harvest 5.442 MJ; 100-grid 'base' (the
cap-check lap): 75.1220 s, 4.414 MJ. Differences -918.6 ms, +1.028 MJ, max |dv| 24.8
km/h; top speed 344.6 / 344.7 km/h. G1 FAIL -> REGISTERED OUTCOME: the R26 Monza half
is re-solved on the 120 m/s grid (both worlds) -- which also puts R26 and R27 on one
grid.
Reading (recorded, does not change the outcome): G1 was mis-designed. It compared ONE
start, and the 100-grid 'base' lap was a slow local optimum (0.92 s off the R26 fast
best-of 74.203 s found by 100-grid starts pert, pert1, pert3 in the ladder). The
120-grid 'base' lands on that best-of lap time to the printed millisecond. The check
confounded the grid with the start's local optimum; it should have compared against
the best-of. The difference trace (lifts earlier at the ends of straights, a different
line through Roggia / Lesmo) is a local-optimum difference; R26 never exceeds 345 km/h,
inside both grids.

Run (repo root; ~30 min):
  .venv\\Scripts\\python -u scripts\\grid_check_circuit.py > data\\grid_check.txt 2>&1
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mesh_convergence as mc                                          # noqa: E402

HERE = Path(__file__).resolve().parent
KEY, WORLD, STEM, VERSION = "monza", "fast", "r26", "R26"
DS, CAP, START = 6.0, 8.5, "base"
G1_LAP_S, G1_HARV_MJ, G1_V_KMH = 1e-3, 0.01, 0.1


def lap_name():
    return f"ds{DS:g}_r{CAP:g}_{START}.npz"


def old_file():
    return mc.results_dir(VERSION, KEY, WORLD) / lap_name()


def new_dir():
    return mc.results_dir(VERSION, KEY, WORLD) / "grid120_check"


def compare(a, b):
    """Pure: differences between two saved laps on the same mesh."""
    if len(a["s"]) != len(b["s"]) or not np.allclose(a["s"], b["s"]):
        raise ValueError("the two laps are on different meshes")
    dv = (np.asarray(b["v"]) - np.asarray(a["v"])) * 3.6
    return dict(d_lap=float(b["lap"]) - float(a["lap"]),
                d_harv=float(b["harvest"]) - float(a["harvest"]),
                dv=dv, max_dv=float(np.max(np.abs(dv))))


def main():
    from stresstest.physics.collocation import MODEL_FORM
    if not old_file().exists():
        raise SystemExit(f"missing the 100 m/s-grid lap {old_file()}")
    new = new_dir() / lap_name()
    if not new.exists():
        mc.OUT = new_dir()
        mc.OUT.mkdir(parents=True, exist_ok=True)
        ctx = mc.setup(STEM, KEY, WORLD)
        mc.solve_one(ctx, DS, CAP, START)
    a = dict(np.load(old_file(), allow_pickle=False))
    b = dict(np.load(new, allow_pickle=False))
    ok_c1 = all(not bool(d["failed"]) and bool(d["success"])
                and str(d.get("model_form", "")) == MODEL_FORM for d in (a, b))
    print(f"=== G1: {VERSION} Monza/{WORLD} {CAP:g} MJ '{START}', cap tables 100 vs 120 m/s ===")
    print(f"C1 both solves successful, current model : {'PASS' if ok_c1 else 'FAIL'}")
    if not ok_c1:
        return
    c = compare(a, b)
    print(f"   lap     {float(a['lap']):.4f} -> {float(b['lap']):.4f} s   (diff "
          f"{c['d_lap']*1e3:+.3f} ms)")
    print(f"   harvest {float(a['harvest']):.4f} -> {float(b['harvest']):.4f} MJ (diff "
          f"{c['d_harv']:+.4f})")
    print(f"   max |v diff| over the lap {c['max_dv']:.3f} km/h; top speed "
          f"{np.max(a['v'])*3.6:.1f} / {np.max(b['v'])*3.6:.1f} km/h")
    ok = (abs(c["d_lap"]) <= G1_LAP_S and abs(c["d_harv"]) <= G1_HARV_MJ
          and c["max_dv"] <= G1_V_KMH)
    print(f"G1 lap <= {G1_LAP_S*1e3:g} ms, harvest <= {G1_HARV_MJ} MJ, v <= {G1_V_KMH} km/h : "
          f"{'PASS -> keep the R26 Monza half' if ok else 'FAIL -> re-solve the R26 half'}")
    import matplotlib.pyplot as plt
    for name, y, lab in (("validation", None, None),
                         ("engineering", c["dv"], "v(120 grid) - v(100 grid) [km/h]")):
        fig, ax = plt.subplots(figsize=(11, 3.8))
        if y is None:
            ax.plot(a["s"], np.asarray(a["v"]) * 3.6, lw=1.2, label="100 m/s grid")
            ax.plot(b["s"], np.asarray(b["v"]) * 3.6, "--", lw=1.0, label="120 m/s grid")
            ax.set_ylabel("speed [km/h]")
            ax.legend(fontsize=8)
        else:
            ax.plot(a["s"], y, lw=1.0)
            ax.axhline(G1_V_KMH, color="tab:red", ls=":", lw=1)
            ax.axhline(-G1_V_KMH, color="tab:red", ls=":", lw=1)
            ax.set_ylabel(lab)
        ax.set_xlabel("lap distance s [m]")
        ax.set_title(f"G1 [{VERSION}] Monza/{WORLD} {CAP:g} MJ '{START}': cap-table grid "
                     f"100 vs 120 m/s", fontsize=9)
        ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(HERE / f"grid_check_{name}.png", dpi=130)
        plt.close(fig)
    print("figures: scripts/grid_check_{validation,engineering}.png")


if __name__ == "__main__":
    main()