"""Suzuka elevation + grade graphs (Rule 14), from the OpenF1 z channel.

Reuses the cached OpenF1 lap (no new network call) and the geometry kernel.
Run:  .venv\\Scripts\\python scripts\\plot_world_suzuka_elevation.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.world.geometry import arc_length, elevation_grade
from stresstest.world.openf1 import load_fastest_lap_xy

HERE = Path(__file__).resolve().parent

YEAR, COUNTRY, SESSION = 2026, "Japan", "Qualifying"
ELEV_SMOOTH_PER_POINT = 2.0   # UnivariateSpline s = ELEV_SMOOTH_PER_POINT * n (knob, Rule 24)
SUZUKA_ELEV_RANGE_M = 40.0    # approx public elevation change, cross-check only
G = 9.81


def main():
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    x, y, z = trace.x, trace.y, trace.z
    n = len(x)
    s = arc_length(x, y)
    smooth = ELEV_SMOOTH_PER_POINT * n
    z_sm, grade, theta = elevation_grade(s, z, smooth=smooth)

    # Rule 3: ranges before plotting
    gmax = float(np.abs(grade).max())
    i_g = int(np.argmax(np.abs(grade)))
    print(f"=== {trace.circuit} elevation ({YEAR} {SESSION}, OpenF1 z) ===")
    print(f"raw samples             : {n}")
    print(f"smoothing factor s      : {smooth:.0f}")
    print(f"elevation range (raw)   : {z.max() - z.min():6.1f} m")
    print(f"elevation range (smooth): {z_sm.max() - z_sm.min():6.1f} m")
    print(f"public approx range     : {SUZUKA_ELEV_RANGE_M:6.1f} m")
    print(f"grade range             : {grade.min()*100:+.1f} .. {grade.max()*100:+.1f} %")
    print(f"max |grade|             : {gmax*100:.1f} %  "
          f"(theta {np.degrees(np.arctan(gmax)):.1f} deg, "
          f"g*sin = {G*np.sin(np.arctan(gmax)):.2f} m/s2)  at s = {s[i_g]:.0f} m")

    # VALIDATION: raw z vs smoothed z(s)
    fig1, ax1 = plt.subplots(figsize=(11, 4))
    ax1.scatter(s, z, s=6, alpha=0.3, color="tab:blue", label="raw OpenF1 z")
    ax1.plot(s, z_sm, lw=1.4, color="tab:red", label="smoothed z(s)")
    ax1.set_xlabel("arc length s (m)")
    ax1.set_ylabel("elevation z (m)")
    ax1.set_title(f"{trace.circuit} elevation profile z(s) (validation)")
    ax1.legend(loc="best", fontsize=9)
    ax1.grid(True, alpha=0.3)
    out1 = HERE / "plot_world_suzuka_elevation_profile.png"
    fig1.savefig(out1, dpi=130, bbox_inches="tight")

    # ENGINEERING: grade(s) in %
    fig2, ax2 = plt.subplots(figsize=(11, 4))
    ax2.plot(s, grade * 100, lw=1.0, color="tab:green")
    ax2.axhline(0.0, color="grey", lw=0.8, alpha=0.6)
    ax2.plot(s[i_g], grade[i_g] * 100, "o", color="black", ms=6,
             label=f"max |grade| = {gmax*100:.1f} %")
    ax2.set_xlabel("arc length s (m)")
    ax2.set_ylabel("grade dz/ds (%)")
    ax2.set_title(f"{trace.circuit} grade profile (engineering)")
    ax2.legend(loc="best", fontsize=9)
    ax2.grid(True, alpha=0.3)
    out2 = HERE / "plot_world_suzuka_elevation_grade.png"
    fig2.savefig(out2, dpi=130, bbox_inches="tight")

    print(f"\nwrote {out1.name} and {out2.name} into scripts/")


if __name__ == "__main__":
    main()