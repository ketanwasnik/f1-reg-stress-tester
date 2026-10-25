"""Mass group — C4.1/C4.2/C4.5.2/C4.6, two graphs (Rule 14).

  VALIDATION  : the encoded mass scalars as bars (base masses, driver floor,
                heat-hazard increments) — confirms the YAML values.
  ENGINEERING : the C4.2 axle-load envelope — front (0.44) and rear (0.54)
                minimum axle masses vs the C4.1 minimum mass, with the ~2%
                unconstrained margin shaded. The minimum mass is swept over an
                NTM-dependent range; NTM itself is FITTED-later, so no tyre-mass
                number is asserted (the x-axis is 726 + NTM).

All values read from the rulebook; nothing hardcoded (Rule 23).
Run:  .venv\\Scripts\\python scripts\\plot_mass_r26.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import matplotlib.pyplot as plt
from stresstest.rulebook.loader import load_rulebook

rb = load_rulebook("r26")
c41 = rb["C4.1"].value
c42 = rb["C4.2"].value
driver = rb["C4.5.2"].value
c46 = rb["C4.6"].value

base_q = c41["quali_sq_base"]
base_o = c41["other_base"]
f_fac = c42["front_axle_factor"]
r_fac = c42["rear_axle_factor"]

# ---- Rule 3: print summary BEFORE plotting ----------------------------
print("=" * 58)
print("R26 mass group — C4.1, C4.2, C4.5.2, C4.6")
print("=" * 58)
print(f"base min mass  : {base_q:.0f} kg (Quali/SQ)  {base_o:.0f} kg (other)")
print(f"axle factors   : front {f_fac}  rear {r_fac}  "
      f"(free {1 - f_fac - r_fac:.2f})")
print(f"driver+ballast : {driver:.0f} kg floor")
print(f"heat hazard    : {c46['heat_hazard_ttcs']:.0f} kg TTCS  "
      f"{c46['heat_hazard_other']:.0f} kg other")
print("-" * 58)
print("Axle floors at base (NTM=0):")
print(f"  Quali/SQ: front>={f_fac*base_q:.2f}  rear>={r_fac*base_q:.2f} kg")
print("=" * 58)

# ---- VALIDATION: mass scalars as bars ---------------------------------
fig1, ax1 = plt.subplots(figsize=(8, 5))
labels = ["Base\nQuali/SQ", "Base\nother", "Driver+\nballast",
          "Heat haz\nTTCS", "Heat haz\nother"]
vals = [base_q, base_o, driver, c46["heat_hazard_ttcs"],
        c46["heat_hazard_other"]]
colors = ["tab:blue", "tab:cyan", "tab:purple", "tab:red", "tab:orange"]
bars = ax1.bar(labels, vals, color=colors, width=0.6)
for b, v in zip(bars, vals):
    ax1.text(b.get_x() + b.get_width() / 2, v + max(vals) * 0.015,
             f"{v:.0f}", ha="center", fontsize=10)
ax1.set_ylabel("Mass (kg)")
ax1.set_title("R26 C4 — encoded mass limits (VALIDATION)")
ax1.grid(alpha=0.3, axis="y")
out1 = Path(__file__).resolve().parent / "mass_limits_r26.png"
fig1.tight_layout(); fig1.savefig(out1, dpi=130)
print(f"saved {out1.name}")

# ---- ENGINEERING: axle-load envelope vs min mass ----------------------
# Sweep the C4.1 minimum mass over an NTM-dependent range (726 + NTM).
# NTM is FITTED-later; shown as the x-axis offset, no value asserted.
Mmin = np.linspace(base_q, base_q + 40.0, 400)   # NTM in [0, 40] kg bracket
front_floor = f_fac * Mmin
rear_floor = r_fac * Mmin

fig2, ax2 = plt.subplots(figsize=(8, 5))
ax2.plot(Mmin, rear_floor, lw=2, color="tab:red",
         label=f"rear floor = {r_fac}·Mmin")
ax2.plot(Mmin, front_floor, lw=2, color="tab:blue",
         label=f"front floor = {f_fac}·Mmin")
ax2.fill_between(Mmin, front_floor + rear_floor, Mmin, color="grey",
                 alpha=0.2, label="unconstrained ~2%")
ax2.set_xlabel("C4.1 minimum mass = 726 + NTM (kg)  [NTM FITTED later]")
ax2.set_ylabel("Minimum axle mass (kg)")
ax2.set_title("R26 C4.2 — axle-load floors vs minimum mass (ENGINEERING)")
ax2.legend(loc="center left")
ax2.grid(alpha=0.3)
out2 = Path(__file__).resolve().parent / "mass_axle_envelope_r26.png"
fig2.tight_layout(); fig2.savefig(out2, dpi=130)
print(f"saved {out2.name}")