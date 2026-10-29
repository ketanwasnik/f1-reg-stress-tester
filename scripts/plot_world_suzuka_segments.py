"""Suzuka corner/straight segmentation + the candidate Straight Mode Zones.

Loads the cached OpenF1 lap, builds kappa(s) with the committed geometry kernel,
segments the lap (periodic, so the main straight joins across s=0), and draws
two graphs (Rule 14): the track with corners and the two longest straights, and
|kappa(s)| with the segmentation overlaid. The two longest straights are the
candidate Straight Mode Zones to validate against the 2026 Suzuka map.

Run:  .venv\\Scripts\\python scripts\\plot_world_suzuka_segments.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.world.geometry import track_geometry
from stresstest.world.openf1 import load_fastest_lap_xy
from stresstest.world.segment import segment_track

HERE = Path(__file__).resolve().parent

YEAR, COUNTRY, SESSION = 2026, "Japan", "Qualifying"
SMOOTH_PER_POINT = 0.5     # matches the committed curvature module
R_CORNER = 200.0           # radius cutoff: tighter than this = corner (knob, Rule 24)
MIN_STRAIGHT = 150.0       # shortest run counted as a straight, m (knob)


def _mask(s, sg):
    if sg.wraps:
        return (s >= sg.s0) | (s <= sg.s1)
    return (s >= sg.s0) & (s <= sg.s1)


def main():
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    x, y = trace.x, trace.y
    n = len(x)
    geo = track_geometry(x, y, smooth=SMOOTH_PER_POINT * n, n_eval=max(2000, n))
    segs = segment_track(geo.s, geo.kappa, r_corner=R_CORNER, min_straight=MIN_STRAIGHT)

    corners = [sg for sg in segs if sg.kind == "corner"]
    straights = [sg for sg in segs if sg.kind == "straight"]
    ranked = sorted(straights, key=lambda sg: sg.length, reverse=True)

    print(f"=== {trace.circuit} segmentation ({YEAR} {SESSION}) ===")
    print(f"R_corner={R_CORNER:.0f} m (kappa_c={1/R_CORNER:.4f})  min_straight={MIN_STRAIGHT:.0f} m")
    print(f"corners detected : {len(corners)}  (FIA numbered turns: 18)")
    print(f"straights        : {len(straights)}")
    print("candidate Straight Mode Zones (2 longest):")
    for sg in ranked[:2]:
        tag = " (wraps s=0)" if sg.wraps else ""
        print(f"  s {sg.s0:5.0f}->{sg.s1:5.0f}  len {sg.length:5.0f} m{tag}")

    # --- GRAPH 1: track with corners + the two longest straights ---
    fig1, ax1 = plt.subplots(figsize=(9, 7))
    ax1.plot(geo.x, geo.y, lw=1.0, color="0.6", zorder=1)
    for sg, col in zip(ranked[:2], ["tab:red", "tab:orange"]):
        m = _mask(geo.s, sg)
        ax1.plot(geo.x[m], geo.y[m], ".", ms=3, color=col, alpha=0.85, zorder=2,
                 label=f"straight {sg.length:.0f} m{' (wraps)' if sg.wraps else ''}")
    for i, c in enumerate(corners, 1):
        j = int(np.argmin(np.abs(geo.s - c.apex_s)))
        ax1.plot(geo.x[j], geo.y[j], "o", color="tab:blue", ms=5, zorder=3)
        ax1.annotate(str(i), (geo.x[j], geo.y[j]), fontsize=7,
                     xytext=(3, 3), textcoords="offset points")
    ax1.set_aspect("equal", adjustable="datalim")
    ax1.set_xlabel("x (m)")
    ax1.set_ylabel("y (m)")
    ax1.set_title(f"{trace.circuit} segmentation \u2014 corners + longest straights (validation)")
    ax1.legend(loc="best", fontsize=8)
    ax1.grid(True, alpha=0.3)
    out1 = HERE / "plot_world_suzuka_segments_track.png"
    fig1.savefig(out1, dpi=130, bbox_inches="tight")

    # --- GRAPH 2: |kappa(s)| with segmentation ---
    fig2, ax2 = plt.subplots(figsize=(11, 4))
    ax2.plot(geo.s, np.abs(geo.kappa), lw=1.0, color="tab:purple")
    ax2.axhline(1.0 / R_CORNER, color="grey", ls="--", lw=0.9,
                label=f"corner cutoff 1/{R_CORNER:.0f} = {1/R_CORNER:.4f}")
    for c in corners:
        if not c.wraps:
            ax2.axvspan(c.s0, c.s1, color="tab:blue", alpha=0.15)
    for sg in ranked[:2]:
        if sg.wraps:
            ax2.axvspan(sg.s0, geo.s[-1], color="tab:red", alpha=0.12)
            ax2.axvspan(geo.s[0], sg.s1, color="tab:red", alpha=0.12)
        else:
            ax2.axvspan(sg.s0, sg.s1, color="tab:red", alpha=0.12)
    ax2.set_xlabel("arc length s (m)")
    ax2.set_ylabel("|kappa| (1/m)")
    ax2.set_title(f"{trace.circuit} |\u03ba(s)| with segmentation (engineering)")
    ax2.legend(loc="best", fontsize=9)
    ax2.grid(True, alpha=0.3)
    out2 = HERE / "plot_world_suzuka_segments_kappa.png"
    fig2.savefig(out2, dpi=130, bbox_inches="tight")

    print(f"\nwrote {out1.name} and {out2.name} into scripts/")


if __name__ == "__main__":
    main()