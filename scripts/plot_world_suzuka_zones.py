"""Suzuka zone/line registry overlaid on the track and on the s-axis (Rule 14).

Loads the cached lap, segments it, builds the published zone/line registry, and
draws two graphs: the registry on the track (validation vs the FIA map) and a
linear s-axis strip of the zones and lines (engineering). Also prints the
registry as a provenance-tagged table.

Run:  .venv\\Scripts\\python scripts\\plot_world_suzuka_zones.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.world.geometry import track_geometry
from stresstest.world.openf1 import load_fastest_lap_xy
from stresstest.world.segment import segment_track
from stresstest.world.zones import build_suzuka_zones

HERE = Path(__file__).resolve().parent

YEAR, COUNTRY, SESSION = 2026, "Japan", "Qualifying"
SMOOTH_PER_POINT = 0.5
R_CORNER = 200.0
MIN_STRAIGHT = 150.0


def _zone_mask(s, z):
    if z.wraps:
        return (s >= z.s0) | (s <= z.s1)
    return (s >= z.s0) & (s <= z.s1)


def _s_to_xy(geo, s_val):
    j = int(np.argmin(np.abs(geo.s - s_val)))
    return geo.x[j], geo.y[j]


def main():
    trace = load_fastest_lap_xy(YEAR, COUNTRY, SESSION)
    x, y = trace.x, trace.y
    n = len(x)
    geo = track_geometry(x, y, smooth=SMOOTH_PER_POINT * n, n_eval=max(2000, n))
    segs = segment_track(geo.s, geo.kappa, r_corner=R_CORNER, min_straight=MIN_STRAIGHT)
    cz = build_suzuka_zones(segs, lap_length=geo.s[-1])

    print(f"=== {cz.circuit} zone/line registry ({YEAR} {SESSION}) ===")
    print(f"lap length: {cz.lap_length:.0f} m")
    print(f"{'object':22s} {'s / span (m)':18s} {'tag':8s} note")
    c = cz.control_line
    print(f"{c.name:22s} {c.s:<18.0f} {c.tag:8s} {c.note}")
    for z in cz.straight_mode_zones:
        span = f"{z.s0:.0f}->{z.s1:.0f}{'(wrap)' if z.wraps else ''} [{z.length:.0f}m]"
        print(f"{z.name:22s} {span:18s} {z.tag:8s} {z.note}")
    a = cz.overtake_activation
    print(f"{a.name:22s} {a.s:<18.0f} {a.tag:8s} {a.note}")
    d = cz.overtake_detection
    print(f"{d.name:22s} {d.s:<18.0f} {d.tag:8s} {d.note}")
    print(f"{'power_limited_sectors':22s} {'(swept)':18s} {'SWEPT':8s} C5.2.8-iii; non-public (A6)")

    # --- GRAPH 1: registry on the track (validation vs map) ---
    fig1, ax1 = plt.subplots(figsize=(9, 7))
    ax1.plot(geo.x, geo.y, lw=1.0, color="0.6", zorder=1)
    for z, col in zip(cz.straight_mode_zones, ["tab:red", "tab:orange"]):
        m = _zone_mask(geo.s, z)
        ax1.plot(geo.x[m], geo.y[m], ".", ms=3, color=col, alpha=0.85, zorder=2,
                 label=f"SMZ {z.name} ({z.length:.0f} m)")
    # detection swept span (back straight end -> activation)
    md = (geo.s >= cz.overtake_detection.s - (cz.overtake_activation.s - cz.straight_mode_zones[1].s1) / 2) & \
         (geo.s <= cz.overtake_activation.s)
    ax1.plot(geo.x[md], geo.y[md], lw=4, color="tab:green", alpha=0.3, zorder=1,
             label="detection (swept)")
    for ln, mk, col in [(cz.control_line, "s", "black"),
                        (cz.overtake_activation, "^", "tab:blue"),
                        (cz.overtake_detection, "o", "tab:green")]:
        xx, yy = _s_to_xy(geo, ln.s)
        ax1.plot(xx, yy, mk, color=col, ms=10, zorder=4,
                 label=f"{ln.name} [{ln.tag}]")
    ax1.set_aspect("equal", adjustable="datalim")
    ax1.set_xlabel("x (m)")
    ax1.set_ylabel("y (m)")
    ax1.set_title(f"{cz.circuit} zone/line registry on track (validation vs map)")
    ax1.legend(loc="best", fontsize=7)
    ax1.grid(True, alpha=0.3)
    out1 = HERE / "plot_world_suzuka_zones_track.png"
    fig1.savefig(out1, dpi=130, bbox_inches="tight")

    # --- GRAPH 2: linear s-axis strip (engineering) ---
    L = cz.lap_length
    fig2, ax2 = plt.subplots(figsize=(11, 2.4))
    ax2.axhline(0, color="0.7", lw=8, solid_capstyle="butt")  # the lap as a bar
    for z, col in zip(cz.straight_mode_zones, ["tab:red", "tab:orange"]):
        if z.wraps:
            ax2.plot([z.s0, L], [0, 0], lw=8, color=col, solid_capstyle="butt")
            ax2.plot([0, z.s1], [0, 0], lw=8, color=col, solid_capstyle="butt")
        else:
            ax2.plot([z.s0, z.s1], [0, 0], lw=8, color=col, solid_capstyle="butt")
    ax2.axvspan(cz.straight_mode_zones[1].s1, cz.overtake_activation.s,
                color="tab:green", alpha=0.2, label="detection swept range")
    for ln, col in [(cz.control_line, "black"),
                    (cz.overtake_activation, "tab:blue"),
                    (cz.overtake_detection, "tab:green")]:
        ax2.axvline(ln.s, color=col, lw=1.5)
        ax2.annotate(ln.name.replace("overtake_", "").replace("_line", ""),
                     (ln.s, 0.6), fontsize=7, rotation=90, va="bottom")
    ax2.set_xlim(0, L)
    ax2.set_ylim(-1, 1.5)
    ax2.set_yticks([])
    ax2.set_xlabel("arc length s (m)")
    ax2.set_title(f"{cz.circuit} zones & lines along s (engineering)")
    ax2.legend(loc="upper right", fontsize=8)
    out2 = HERE / "plot_world_suzuka_zones_strip.png"
    fig2.savefig(out2, dpi=130, bbox_inches="tight")

    print(f"\nwrote {out1.name} and {out2.name} into scripts/")


if __name__ == "__main__":
    main()