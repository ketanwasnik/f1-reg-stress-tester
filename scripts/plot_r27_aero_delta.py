"""R27 group (ii) — aero delta, two graphs (Rule 14).

  VALIDATION  : the FW/RW transition times R26 vs R27 as grouped bars, with the
                fail-safe flag flip annotated — confirms the overlay applied
                both changes to both wings.
  ENGINEERING : the mid-transition travel distance d = v*t vs speed, R26 (400
                ms) vs R27 (300 ms) — how much the aero-in-flux window shrinks
                in 2027 (an H1 closing-speed factor).

All values read from the composed rulebooks; nothing hardcoded (Rule 23).
Run:  .venv\\Scripts\\python scripts\\plot_r27_aero_delta.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import matplotlib.pyplot as plt
from stresstest.rulebook.loader import load_rulebook

KPH = 1000.0 / 3600.0

r26 = load_rulebook("r26")
r27 = load_rulebook("r27")
t26 = r26["C3.10.10"].value["transition_time_ms"]
t27 = r27["C3.10.10"].value["transition_time_ms"]

# ---- Rule 3: print summary BEFORE plotting ----------------------------
print("=" * 58)
print("R27 group (ii) — aero delta vs R26")
print("=" * 58)
for a in ("C3.10.10", "C3.11.6"):
    print(f"{a}: {r26[a].value['transition_time_ms']:.0f} -> "
          f"{r27[a].value['transition_time_ms']:.0f} ms   "
          f"fail->Corner {r26[a].value['failure_returns_to_corner']} -> "
          f"{r27[a].value['failure_returns_to_corner']}")
print("-" * 58)
print("Mid-transition travel d = v*t:")
for vk in (100, 210, 330):
    d26 = vk * KPH * t26 / 1000.0
    d27 = vk * KPH * t27 / 1000.0
    print(f"  {vk:3d} kph : R26 {d26:5.2f} m -> R27 {d27:5.2f} m  "
          f"(-{d26-d27:.2f} m)")
print("=" * 58)

# ---- VALIDATION: transition times R26 vs R27 --------------------------
fig1, ax1 = plt.subplots(figsize=(7.5, 5))
labels = ["FW\nC3.10.10", "RW\nC3.11.6"]
x = np.arange(len(labels))
w = 0.36
r26_t = [r26[a].value["transition_time_ms"] for a in ("C3.10.10", "C3.11.6")]
r27_t = [r27[a].value["transition_time_ms"] for a in ("C3.10.10", "C3.11.6")]
ax1.bar(x - w / 2, r26_t, w, color="tab:blue", label="R26")
ax1.bar(x + w / 2, r27_t, w, color="tab:red", label="R27")
for xi, a in enumerate(("C3.10.10", "C3.11.6")):
    ax1.text(xi - w / 2, r26_t[xi] + 6, f"{r26_t[xi]:.0f}", ha="center",
             fontsize=10)
    ax1.text(xi + w / 2, r27_t[xi] + 6, f"{r27_t[xi]:.0f}", ha="center",
             fontsize=10)
    ax1.text(xi, 150,
             f"fail→Corner\n{r26[a].value['failure_returns_to_corner']} → "
             f"{r27[a].value['failure_returns_to_corner']}",
             ha="center", fontsize=8, color="dimgrey")
ax1.set_xticks(x); ax1.set_xticklabels(labels)
ax1.set_ylabel("Max transition time (ms)")
ax1.set_ylim(0, 460)
ax1.set_title("Aero transition time R26 vs R27 (VALIDATION)")
ax1.legend(loc="upper right")
ax1.grid(alpha=0.3, axis="y")
out1 = Path(__file__).resolve().parent / "r27_aero_transition_delta.png"
fig1.tight_layout(); fig1.savefig(out1, dpi=130)
print(f"saved {out1.name}")

# ---- ENGINEERING: mid-transition distance R26 vs R27 ------------------
v = np.linspace(50.0, 360.0, 400)
d26 = v * KPH * (t26 / 1000.0)
d27 = v * KPH * (t27 / 1000.0)

fig2, ax2 = plt.subplots(figsize=(8, 5))
ax2.plot(v, d26, lw=2, color="tab:blue", label=f"R26 ({t26:.0f} ms)")
ax2.plot(v, d27, lw=2, color="tab:red", label=f"R27 ({t27:.0f} ms)")
ax2.fill_between(v, d27, d26, color="tab:green", alpha=0.15,
                 label="window shrink")
for vk in (330.0,):
    for d, col in ((d26, "tab:blue"), (d27, "tab:red")):
        dm = vk * KPH * ((t26 if col == "tab:blue" else t27) / 1000.0)
        ax2.plot(vk, dm, "ko", ms=4)
        ax2.annotate(f"{dm:.1f} m", (vk, dm), textcoords="offset points",
                     xytext=(-50, 4), fontsize=9)
ax2.set_xlabel("Car speed (kph)")
ax2.set_ylabel("Track distance mid-transition d = v·t (m)")
ax2.set_title("Aero-in-flux window R26 vs R27 (ENGINEERING)")
ax2.legend(loc="upper left")
ax2.grid(alpha=0.3)
out2 = Path(__file__).resolve().parent / "r27_aero_distance_delta.png"
fig2.tight_layout(); fig2.savefig(out2, dpi=130)
print(f"saved {out2.name}")