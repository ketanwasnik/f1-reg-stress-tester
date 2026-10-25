"""Group 5 — C5.12.3 (min torque floor) + C5.13.1 (pedal latency), two graphs
(Rule 14).

  VALIDATION  : the C5.12.3 minimum torque-demand curve T_min(N) drawn from the
                encoded slope/intercept, endpoints annotated — confirms the YAML
                reproduces -0.0027*N - 30 (Nm).
  ENGINEERING : two panels of what those limits mean physically —
                  (left)  the braking-power ceiling |T_min|*omega vs rpm,
                  (right) the C5.13.1 control-lag distance d = v*t vs speed.

Everything is read from the rulebook; nothing hardcoded here (Rule 23).
Run:  .venv\\Scripts\\python scripts\\plot_demand_shaping_r26.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import matplotlib.pyplot as plt
from stresstest.rulebook.loader import load_rulebook

KPH = 1000.0 / 3600.0

rb = load_rulebook("r26")
seg = rb["C5.12.3"].value["segments"][0]
slope = seg["slope"]
intercept = seg["intercept"]
latency_ms = rb["C5.13.1"].value

N = np.linspace(0.0, 15000.0, 400)
T_min = slope * N + intercept                      # Nm
omega = N * 2 * np.pi / 60.0                        # rad/s
P_brake = np.abs(T_min) * omega / 1000.0           # kW

# ---- Rule 3: print a summary BEFORE plotting --------------------------
print("=" * 60)
print("R26 group 5 — demand shaping (C5.12.3, C5.13.1)")
print("=" * 60)
print(f"T_min(N) = {slope}*N - {abs(intercept):.0f}  (Nm)")
for n in (0, 10000, 15000):
    t = slope * n + intercept
    p = abs(t) * (n * 2 * np.pi / 60.0) / 1000.0
    print(f"  N={n:5d}  T_min={t:7.2f} Nm   |brake P|={p:6.1f} kW")
print(f"pedal-to-demand latency : {latency_ms:.0f} ms")
for vk in (100, 210, 330):
    print(f"  {vk:3d} kph  control-lag d = {vk*KPH*latency_ms/1000.0:4.2f} m")
print("=" * 60)

# ---- VALIDATION: T_min(N) ---------------------------------------------
fig1, ax1 = plt.subplots(figsize=(8, 5))
ax1.plot(N, T_min, lw=2, color="tab:purple",
         label=f"T_min = {slope}·N − {abs(intercept):.0f}")
ax1.axhline(0.0, color="grey", lw=0.8)
for n in (0.0, 15000.0):
    t = slope * n + intercept
    ax1.plot(n, t, "ko", ms=4)
    ax1.annotate(f"{t:.1f} Nm", (n, t), textcoords="offset points",
                 xytext=(8, -12 if n == 0 else 4), fontsize=9)
ax1.set_xlabel("Engine speed N (rpm)")
ax1.set_ylabel("Minimum driver torque demand (Nm)")
ax1.set_title("R26 C5.12.3 — min torque-demand floor (VALIDATION)")
ax1.legend(loc="upper right")
ax1.grid(alpha=0.3)
out1 = Path(__file__).resolve().parent / "demand_torque_floor_r26.png"
fig1.tight_layout(); fig1.savefig(out1, dpi=130)
print(f"saved {out1.name}")

# ---- ENGINEERING: braking-power ceiling + latency distance ------------
fig2, (axL, axR) = plt.subplots(1, 2, figsize=(12, 5))

axL.plot(N, P_brake, lw=2, color="tab:red")
p15 = abs(slope * 15000 + intercept) * (15000 * 2 * np.pi / 60.0) / 1000.0
axL.plot(15000, p15, "ko", ms=4)
axL.annotate(f"{p15:.1f} kW", (15000, p15), textcoords="offset points",
             xytext=(-70, -4), fontsize=9)
axL.set_xlabel("Engine speed N (rpm)")
axL.set_ylabel("Max legal engine-braking power |T_min|·ω (kW)")
axL.set_title("C5.12.3 braking-power ceiling (ENGINEERING)")
axL.grid(alpha=0.3)

v_kph = np.linspace(50.0, 360.0, 400)
d_lag = v_kph * KPH * (latency_ms / 1000.0)
axR.plot(v_kph, d_lag, lw=2, color="tab:blue")
for vk in (210.0, 330.0):
    d = vk * KPH * (latency_ms / 1000.0)
    axR.plot(vk, d, "ko", ms=4)
    axR.annotate(f"{d:.2f} m", (vk, d), textcoords="offset points",
                 xytext=(-48, 6), fontsize=9)
axR.set_xlabel("Car speed (kph)")
axR.set_ylabel("Control-lag distance d = v·t (m)")
axR.set_title(f"C5.13.1 travel during {latency_ms:.0f} ms latency "
              "(ENGINEERING)")
axR.grid(alpha=0.3)

out2 = Path(__file__).resolve().parent / "demand_engineering_r26.png"
fig2.tight_layout(); fig2.savefig(out2, dpi=130)
print(f"saved {out2.name}")