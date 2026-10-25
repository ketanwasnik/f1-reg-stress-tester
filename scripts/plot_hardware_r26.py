"""Hardware group — C9/C10/C11 + B7.2.1c, two graphs (Rule 14).

  VALIDATION  : the C9.8.4 shift durations as bars (up / down / disengage, ms) —
                the one same-unit graphable cluster. Every other encoded value
                (gears, gear-speed req, dimensions, brake ratio, season caps) is
                printed in the console summary and covered by the tests.
  ENGINEERING : the shift-interruption distance d = v*t vs speed, for up (200 ms)
                and down (300 ms) — the track length over which drive is cut.

All values read from the rulebook; nothing hardcoded (Rule 23).
Run:  .venv\\Scripts\\python scripts\\plot_hardware_r26.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import matplotlib.pyplot as plt
from stresstest.rulebook.loader import load_rulebook

KPH = 1000.0 / 3600.0

rb = load_rulebook("r26")
shift = rb["C9.8.4"].value
up = shift["upshift_max_ms"]
down = shift["downshift_max_ms"]
dis = shift["upshift_disengage_max_ms"]
dims = rb["C10.7.2"].value
caps = rb["B7.2.1c"].value

# ---- Rule 3: print ALL encoded values BEFORE plotting -----------------
print("=" * 60)
print("R26 hardware group — C9/C10/C11 + B7.2.1c")
print("=" * 60)
g = rb["C9.6.1"].value
print(f"gears          : {g['forward_gears']}  CVT permitted: {g['cvt_permitted']}")
gs = rb["C9.8.2"].value
print(f"gear-speed req : >= {gs['min_speed_kmh']:.0f} km/h at {gs['at_rpm']:.0f} rpm")
print(f"shift (ms)     : up {up:.0f}  down {down:.0f}  disengage {dis:.0f}")
print(f"rim dia (mm)   : {dims['rim_diameter_min']}-{dims['rim_diameter_max']}  "
      f"lip {dims['lip_external_diameter']}")
print(f"mount width(mm): front {dims['tyre_mounting_width_front']}  "
      f"rear {dims['tyre_mounting_width_rear']}")
print(f"brake ratio    : {rb['C11.6'].value} x rear master-cyl pressure")
print(f"season caps    : <= {caps['max_events_c5_2_10_ii']} events "
      f"(<= {caps['max_events_below_5mj']} below {caps['below_threshold_mj']:.0f} MJ)")
print("-" * 60)
print("Shift-interruption distance d = v*t:")
for vk in (100, 210, 330):
    print(f"  {vk:3d} kph : up {vk*KPH*up/1000.0:5.2f} m   "
          f"down {vk*KPH*down/1000.0:5.2f} m")
print("=" * 60)

# ---- VALIDATION: shift-duration bars ----------------------------------
fig1, ax1 = plt.subplots(figsize=(7, 5))
labels = ["Upshift\nmax", "Downshift\nmax", "Upshift\ndisengage"]
vals = [up, down, dis]
bars = ax1.bar(labels, vals, color=["tab:blue", "tab:red", "tab:cyan"],
               width=0.55)
for b, v in zip(bars, vals):
    ax1.text(b.get_x() + b.get_width() / 2, v + 5, f"{v:.0f} ms",
             ha="center", fontsize=11)
ax1.set_ylabel("Shift duration (ms)")
ax1.set_ylim(0, 340)
ax1.set_title("R26 C9.8.4 — shift durations (VALIDATION)")
ax1.grid(alpha=0.3, axis="y")
out1 = Path(__file__).resolve().parent / "hardware_shift_durations_r26.png"
fig1.tight_layout(); fig1.savefig(out1, dpi=130)
print(f"saved {out1.name}")

# ---- ENGINEERING: shift-interruption distance -------------------------
v = np.linspace(50.0, 360.0, 400)
d_up = v * KPH * (up / 1000.0)
d_down = v * KPH * (down / 1000.0)

fig2, ax2 = plt.subplots(figsize=(8, 5))
ax2.plot(v, d_down, lw=2, color="tab:red",
         label=f"downshift {down:.0f} ms")
ax2.plot(v, d_up, lw=2, color="tab:blue", label=f"upshift {up:.0f} ms")
for vk in (210.0, 330.0):
    for t_ms, col in ((up, "tab:blue"), (down, "tab:red")):
        dm = vk * KPH * (t_ms / 1000.0)
        ax2.plot(vk, dm, "ko", ms=4)
        ax2.annotate(f"{dm:.1f} m", (vk, dm), textcoords="offset points",
                     xytext=(-48, 6), fontsize=8)
ax2.set_xlabel("Car speed (kph)")
ax2.set_ylabel("Distance with drive interrupted d = v·t (m)")
ax2.set_title("R26 C9.8.4 — shift-interruption distance (ENGINEERING)")
ax2.legend(loc="upper left")
ax2.grid(alpha=0.3)
out2 = Path(__file__).resolve().parent / "hardware_shift_distance_r26.png"
fig2.tight_layout(); fig2.savefig(out2, dpi=130)
print(f"saved {out2.name}")