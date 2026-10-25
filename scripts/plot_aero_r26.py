"""Aero group — C3.10.10 (FW) + C3.11.6 (RW), two graphs (Rule 14).

  VALIDATION  : the encoded transition times for both wings drawn as bars
                (both 400 ms in R26), with the failure-mode flag annotated —
                confirms both article entries loaded with identical R26 values.
  ENGINEERING : mid-transition travel distance d = v*t vs speed, for the
                encoded R26 400 ms transition — the track length over which the
                wing config is between Corner and Straight (an H1 contributor).

All values read from the rulebook; nothing hardcoded (Rule 23). Only the
encoded R26 400 ms is plotted — the R27 300 ms is not drawn here (it lands with
the delta overlay, Rule 21: a result names the version it ran on).
Run:  .venv\\Scripts\\python scripts\\plot_aero_r26.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import matplotlib.pyplot as plt
from stresstest.rulebook.loader import load_rulebook

KPH = 1000.0 / 3600.0

rb = load_rulebook("r26")
fw = rb["C3.10.10"].value
rw = rb["C3.11.6"].value
t_fw = fw["transition_time_ms"]
t_rw = rw["transition_time_ms"]

# ---- Rule 3: print summary BEFORE plotting ----------------------------
print("=" * 58)
print("R26 aero group — C3.10.10 (FW), C3.11.6 (RW)")
print("=" * 58)
print(f"FW transition : {t_fw:.0f} ms   fail->Corner: "
      f"{fw['failure_returns_to_corner']}")
print(f"RW transition : {t_rw:.0f} ms   fail->Corner: "
      f"{rw['failure_returns_to_corner']}")
print("-" * 58)
print("Mid-transition travel d = v*t (400 ms):")
for vk in (100, 210, 330):
    print(f"  {vk:3d} kph -> {vk*KPH*t_fw/1000.0:5.2f} m")
print("=" * 58)

# ---- VALIDATION: transition-time bars ---------------------------------
fig1, ax1 = plt.subplots(figsize=(7, 5))
labels = ["FW\nC3.10.10", "RW\nC3.11.6"]
vals = [t_fw, t_rw]
bars = ax1.bar(labels, vals, color=["tab:green", "tab:olive"], width=0.5)
for b, v, flag in zip(bars, vals,
                      (fw["failure_returns_to_corner"],
                       rw["failure_returns_to_corner"])):
    ax1.text(b.get_x() + b.get_width() / 2, v + 6, f"{v:.0f} ms",
             ha="center", fontsize=11)
    ax1.text(b.get_x() + b.get_width() / 2, v / 2,
             f"fail→Corner\n{flag}", ha="center", fontsize=9, color="white")
ax1.set_ylabel("Max transition time (ms)")
ax1.set_ylim(0, 460)
ax1.set_title("R26 C3.10.10 / C3.11.6 — aero transition time (VALIDATION)")
ax1.grid(alpha=0.3, axis="y")
out1 = Path(__file__).resolve().parent / "aero_transition_time_r26.png"
fig1.tight_layout(); fig1.savefig(out1, dpi=130)
print(f"saved {out1.name}")

# ---- ENGINEERING: mid-transition travel distance ----------------------
v = np.linspace(50.0, 360.0, 400)
d = v * KPH * (t_fw / 1000.0)

fig2, ax2 = plt.subplots(figsize=(8, 5))
ax2.plot(v, d, lw=2, color="tab:green",
         label=f"{t_fw:.0f} ms transition (R26)")
for vk in (210.0, 330.0):
    dm = vk * KPH * (t_fw / 1000.0)
    ax2.plot(vk, dm, "ko", ms=4)
    ax2.annotate(f"{dm:.1f} m", (vk, dm), textcoords="offset points",
                 xytext=(-52, 6), fontsize=9)
ax2.set_xlabel("Car speed (kph)")
ax2.set_ylabel("Track distance mid-transition d = v·t (m)")
ax2.set_title("R26 aero — wing config in flux over distance (ENGINEERING)")
ax2.legend(loc="upper left")
ax2.grid(alpha=0.3)
out2 = Path(__file__).resolve().parent / "aero_transition_distance_r26.png"
fig2.tight_layout(); fig2.savefig(out2, dpi=130)
print(f"saved {out2.name}")