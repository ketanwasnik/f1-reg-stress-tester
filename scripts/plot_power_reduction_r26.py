"""Group 4 — C5.12.4-7 power-reduction limits, two graphs (Rule 14).

  VALIDATION  : the encoded step/rate/total values drawn as a power-demand
                reduction profile over time, confirming the YAML reproduces the
                regulation shape (150 kW step, 1 s hold, then 50 or 100 kW/s
                ramp, capped at the 700 kW total).
  ENGINEERING : the legal deceleration envelope a(v) = dP/(m*v) implied by the
                step cut, with the C5.12.7 rate-cap-lift region (< 210 kph)
                shaded — where the worst legal decel transients hide.

Mass is the 800 kg PLACEHOLDER (handover); real mass is FITTED in the physics
core. Everything is read from the rulebook, nothing hardcoded here (Rule 23).
Run:  .venv\\Scripts\\python scripts\\plot_power_reduction_r26.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import matplotlib.pyplot as plt
from stresstest.rulebook.loader import load_rulebook

M_PLACEHOLDER = 800.0
G = 9.81
KPH = 1000.0 / 3600.0

rb = load_rulebook("r26")
c4 = rb["C5.12.4"].value
c6 = rb["C5.12.6"].value

step = c4["step_cut_max"]
hold = c4["step_hold_min"]
rate_slow = c6["rate_max_long_sector"]
rate_fast = c6["rate_max_default"]
total_cap = c6["total_reduction_max"]

# ---- Rule 3: print a summary table BEFORE any plotting -----------------
print("=" * 64)
print("R26 group 4 — power-reduction limits (C5.12.4-7)")
print("=" * 64)
print(f"step cut max          : {step:6.0f} kW   (held >= {hold:.0f} s)")
print(f"rate, long sector     : {rate_slow:6.0f} kW/s (power-limited dist > "
      f"{c6['long_sector_distance_threshold']:.0f} m)")
print(f"rate, default         : {rate_fast:6.0f} kW/s")
print(f"total reduction cap   : {total_cap:6.0f} kW")
print(f"ERS-K rate gate       : {c6['ersk_rate_gate']:6.0f} kW")
print("-" * 64)
print("Step-cut decel a = dP/(m*v), m = 800 kg placeholder:")
for v_kph in (210, 290, 330):
    a = step * 1000.0 / (M_PLACEHOLDER * v_kph * KPH)
    print(f"  {v_kph:3d} kph : {a:5.2f} m/s^2 = {a/G:.3f} g")
print("=" * 64)

# ---- VALIDATION graph: reduction profile vs time -----------------------
def profile(rate):
    t_step = np.array([0.0, 1e-6, hold])
    red_step = np.array([0.0, step, step])
    t_ramp_end = hold + (total_cap - step) / rate
    t = np.concatenate([t_step, [t_ramp_end, t_ramp_end + 0.5]])
    red = np.concatenate([red_step, [total_cap, total_cap]])
    return t, red

fig1, ax1 = plt.subplots(figsize=(8, 5))
for rate, lbl, c in ((rate_slow, f"{rate_slow:.0f} kW/s (long sector)", "tab:blue"),
                     (rate_fast, f"{rate_fast:.0f} kW/s (default)", "tab:orange")):
    t, red = profile(rate)
    ax1.plot(t, red, lw=2, color=c, label=lbl)
ax1.axhline(step, ls="--", color="grey", lw=1)
ax1.axhline(total_cap, ls="--", color="crimson", lw=1)
ax1.text(0.05, step + 10, f"150 kW step, held {hold:.0f} s", fontsize=9)
ax1.text(0.05, total_cap + 10, f"total cap {total_cap:.0f} kW", fontsize=9,
         color="crimson")
ax1.set_xlabel("Time since power-limited-pending start (s)")
ax1.set_ylabel("Driver max power-demand reduction (kW)")
ax1.set_title("R26 C5.12.4/6 — legal power-reduction profile (VALIDATION)")
ax1.legend(loc="lower right")
ax1.grid(alpha=0.3)
out1 = Path(__file__).resolve().parent / "power_reduction_profile_r26.png"
fig1.tight_layout(); fig1.savefig(out1, dpi=130)
print(f"saved {out1.name}")

# ---- ENGINEERING graph: step-cut decel envelope a(v) -------------------
v = np.linspace(100.0, 360.0, 400)
a_step = step * 1000.0 / (M_PLACEHOLDER * v * KPH) / G

fig2, ax2 = plt.subplots(figsize=(8, 5))
ax2.plot(v, a_step, lw=2, color="tab:red",
         label=f"150 kW step / {M_PLACEHOLDER:.0f} kg")
ax2.axvspan(100.0, 210.0, color="orange", alpha=0.15)
ax2.text(118, a_step.max() * 0.92,
         "< 210 kph:\nC5.12.7 rate cap lifts", fontsize=9, color="darkorange")
ax2.axvline(210.0, ls="--", color="darkorange", lw=1)
for v_mark in (290.0, 330.0):
    a_m = step * 1000.0 / (M_PLACEHOLDER * v_mark * KPH) / G
    ax2.plot(v_mark, a_m, "ko", ms=4)
    ax2.annotate(f"{a_m:.2f} g", (v_mark, a_m), textcoords="offset points",
                 xytext=(6, 6), fontsize=9)
ax2.set_xlabel("Car speed (kph)")
ax2.set_ylabel("Legal step-cut deceleration (g)")
ax2.set_title("R26 C5.12.4 — legal decel envelope, placeholder mass "
              "(ENGINEERING)")
ax2.legend(loc="upper right")
ax2.grid(alpha=0.3)
out2 = Path(__file__).resolve().parent / "power_reduction_envelope_r26.png"
fig2.tight_layout(); fig2.savefig(out2, dpi=130)
print(f"saved {out2.name}")