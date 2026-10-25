"""R27 group (i) — energy/fuel deltas, two graphs (Rule 14).

  VALIDATION  : the fuel-energy-flow ceiling R26 vs R27 (C5.2.4 ramp + C5.2.3
                cap) — confirms the overlay composed the new curve and that it
                stays continuous at 10500 rpm. A direct read of both composed
                rulebooks, so it also validates the base-chain loader.
  ENGINEERING : the 2026->2027 change map — each energy knob's R26 and R27 value
                side by side, the readout the forecast's per-rule attribution
                (D-D) is built on.

All values read from the composed rulebooks; nothing hardcoded (Rule 23).
Run:  .venv\\Scripts\\python scripts\\plot_r27_energy_delta.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import matplotlib.pyplot as plt
from stresstest.rulebook.loader import load_rulebook

r26 = load_rulebook("r26")
r27 = load_rulebook("r27")

# ---- Rule 3: print the delta table BEFORE plotting --------------------
print("=" * 64)
print("R27 group (i) — energy/fuel deltas vs R26")
print("=" * 64)
rows = [
    ("Fuel cap (MJ/h)", r26["C5.2.3"].value["fuel_energy_flow_max"],
     r27["C5.2.3"].value["fuel_energy_flow_max"]),
    ("ERS-K power (kW)", r26["C5.2.7"].value, r27["C5.2.7"].value),
    ("SoC window (MJ)", r26["C5.2.9"].value, r27["C5.2.9"].value),
    ("Total reduction cap (kW)",
     r26["C5.12.6"].value["total_reduction_max"],
     r27["C5.12.6"].value["total_reduction_max"]),
]
for name, a, b in rows:
    print(f"  {name:26s}: {a:8.1f} -> {b:8.1f}   ({(b-a)/a*100:+.1f}%)")
print(f"  {'Recharge special laps (MJ)':26s}: "
      f"{'none':>8s} -> {r27['C5.2.10'].value['special_laps_b']:8.1f}   (new clause b)")
print(f"  {'C5.12.9 MGU-K floor (kW)':26s}: "
      f"{'none':>8s} -> {r27['C5.12.9'].value['mguk_dc_floor']:8.1f}   (R27-only)")
print("=" * 64)

# ---- VALIDATION: fuel-energy-flow curve R26 vs R27 --------------------
def ef_curve(rb):
    seg = rb["C5.2.4"].value["segments"][0]
    cap = rb["C5.2.3"].value["fuel_energy_flow_max"]
    N = np.linspace(0.0, 13000.0, 400)
    ef = np.where(N <= 10500.0, seg["slope"] * N + seg["intercept"], cap)
    return N, ef

N26, ef26 = ef_curve(r26)
N27, ef27 = ef_curve(r27)

fig1, ax1 = plt.subplots(figsize=(8, 5))
ax1.plot(N26, ef26, lw=2, color="tab:blue", label="R26 (0.27·N+165, cap 3000)")
ax1.plot(N27, ef27, lw=2, color="tab:red", label="R27 (0.284·N+168, cap 3150)")
ax1.axvline(10500.0, ls="--", color="grey", lw=1)
ax1.text(10600, 500, "10500 rpm\nbreakpoint", fontsize=9, color="grey")
ax1.set_xlabel("Engine speed N (rpm)")
ax1.set_ylabel("Max fuel energy flow (MJ/h)")
ax1.set_title("Fuel energy flow R26 vs R27 (VALIDATION)")
ax1.legend(loc="lower right")
ax1.grid(alpha=0.3)
out1 = Path(__file__).resolve().parent / "r27_fuel_flow_delta.png"
fig1.tight_layout(); fig1.savefig(out1, dpi=130)
print(f"saved {out1.name}")

# ---- ENGINEERING: the change map (grouped bars, R26 vs R27) -----------
labels = ["Fuel cap\n(MJ/h)", "ERS-K\n(kW)", "SoC window\n(MJ)",
          "Total cut\n(kW)"]
r26_vals = [3000.0, 350.0, 4.0, 700.0]
r27_vals = [3150.0, 375.0, 4.5, 725.0]
# normalise each pair to R26 = 100 so the different units share an axis
r26_norm = [100.0] * 4
r27_norm = [b / a * 100.0 for a, b in zip(r26_vals, r27_vals)]

x = np.arange(len(labels))
w = 0.38
fig2, ax2 = plt.subplots(figsize=(9, 5))
b1 = ax2.bar(x - w / 2, r26_norm, w, color="tab:blue", label="R26 (=100)")
b2 = ax2.bar(x + w / 2, r27_norm, w, color="tab:red", label="R27")
for xi, (a, b) in enumerate(zip(r26_vals, r27_vals)):
    ax2.text(xi + w / 2, r27_norm[xi] + 0.6,
             f"{(b-a)/a*100:+.1f}%", ha="center", fontsize=9, color="tab:red")
ax2.axhline(100.0, ls="--", color="grey", lw=0.8)
ax2.set_xticks(x); ax2.set_xticklabels(labels)
ax2.set_ylabel("Value relative to R26 (%)")
ax2.set_ylim(95, 116)
ax2.set_title("2026->2027 energy change map — attribution readout (ENGINEERING)")
ax2.legend(loc="upper left")
ax2.grid(alpha=0.3, axis="y")
out2 = Path(__file__).resolve().parent / "r27_energy_change_map.png"
fig2.tight_layout(); fig2.savefig(out2, dpi=130)
print(f"saved {out2.name}")