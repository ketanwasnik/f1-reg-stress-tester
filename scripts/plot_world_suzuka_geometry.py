"""Suzuka geometry ingest + validation/engineering graphs (Rule 14).

Pulls the 2026 Japanese GP qualifying fastest lap from OpenF1, runs the
geometry kernel, prints a range summary BEFORE plotting (Rule 3), and writes
two PNGs next to this script (Rule 31 plot hygiene).

Run:  .venv\\Scripts\\python scripts\\plot_world_suzuka_geometry.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.world.geometry import arc_length, track_geometry
from stresstest.world.openf1 import load_fastest_lap_xy

HERE = Path(__file__).resolve().parent

YEAR, COUNTRY, SESSION = 2026, "Japan", "Qualifying"
SMOOTH_PER_POINT = 0.5       # splprep s = SMOOTH_PER_POINT * n  (exposed knob, Rule 24)
SUZUKA_LENGTH_M = 5807.0     # public circuit length, cross-check only


def main():
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    x, y = trace.x, trace.y
    n = len(x)
    smooth = SMOOTH_PER_POINT * n
    geo = track_geometry(x, y, smooth=smooth, n_eval=max(2000, n))

    # Rule 3: validate ranges BEFORE plotting.
    s_raw = arc_length(x, y)[-1]
    kmax = float(np.abs(geo.kappa).max())
    i_hair = int(np.argmax(np.abs(geo.kappa)))
    print(f"=== {trace.circuit} geometry ({YEAR} {SESSION}, OpenF1) ===")
    print(f"driver / lap / time   : #{trace.driver_number}  lap {trace.lap_number}"
          f"  {trace.lap_duration:.3f} s")
    print(f"raw position samples  : {n}")
    print(f"smoothing factor s    : {smooth:.0f}")
    print(f"arc length (raw)      : {s_raw:8.1f} m")
    print(f"arc length (smoothed) : {geo.s[-1]:8.1f} m")
    print(f"public circuit length : {SUZUKA_LENGTH_M:8.1f} m")
    print(f"kappa range           : {geo.kappa.min():+.4f} .. {geo.kappa.max():+.4f} 1/m")
    print(f"max |kappa|           : {kmax:.4f} 1/m  (min radius {1.0/kmax:5.1f} m)"
          f"  at s = {geo.s[i_hair]:.0f} m")

    # --- VALIDATION graph: smoothed centreline over raw points ---
    fig1, ax1 = plt.subplots(figsize=(7, 7))
    ax1.scatter(x, y, s=6, alpha=0.3, color="tab:blue", label="raw OpenF1 points")
    ax1.plot(geo.x, geo.y, lw=1.2, color="tab:red", label="smoothed centreline")
    ax1.plot(geo.x[i_hair], geo.y[i_hair], "o", color="black", ms=7,
             label=f"max |\u03ba| (R\u2248{1.0/kmax:.0f} m)")
    ax1.set_aspect("equal", adjustable="datalim")
    ax1.set_xlabel("x (m)")
    ax1.set_ylabel("y (m)")
    ax1.set_title(f"{trace.circuit} centreline \u2014 smoothed vs raw (validation)")
    ax1.legend(loc="best", fontsize=9)
    ax1.grid(True, alpha=0.3)
    out1 = HERE / "plot_world_suzuka_geometry_validation.png"
    fig1.savefig(out1, dpi=130, bbox_inches="tight")

    # --- ENGINEERING graph: kappa(s) ---
    fig2, ax2 = plt.subplots(figsize=(11, 4))
    ax2.plot(geo.s, geo.kappa, lw=1.0, color="tab:purple")
    ax2.axhline(0.0, color="grey", lw=0.8, alpha=0.6)
    ax2.plot(geo.s[i_hair], geo.kappa[i_hair], "o", color="black", ms=6,
             label=f"max |\u03ba| = {kmax:.4f} 1/m (R\u2248{1.0/kmax:.0f} m)")
    ax2.set_xlabel("arc length s (m)")
    ax2.set_ylabel("signed curvature \u03ba (1/m)")
    ax2.set_title(f"{trace.circuit} curvature profile \u03ba(s) (engineering)")
    ax2.legend(loc="best", fontsize=9)
    ax2.grid(True, alpha=0.3)
    out2 = HERE / "plot_world_suzuka_geometry_curvature.png"
    fig2.savefig(out2, dpi=130, bbox_inches="tight")

    print(f"\nwrote {out1.name} and {out2.name} into scripts/")


if __name__ == "__main__":
    main()