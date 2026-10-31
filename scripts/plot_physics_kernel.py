"""Validation + engineering graphs for the physics kernel (grip + EOM).

Validation : apex_speed(R) with zero downforce must lie on the textbook
             skidpad law v = sqrt(mu*g*R). Kernel markers over the analytic
             line confirms the closed form is implemented correctly.
Engineering: apex_speed(R) WITH downforce, over the mu a-priori sweep, showing
             the downforce-limited ("flat corner", H2) threshold R* = mu*q_l/m
             beyond which there is no lateral speed cap. Suzuka hairpin and 130R
             radii (from the completed world module) mark where real corners
             fall. mu, q_l here are PLACEHOLDER a-priori values, NOT fitted:
             speeds are illustrative; the fitted params arrive in the aero+grip
             fit (Stage 3 module 3). Run:
   .venv\\Scripts\\python scripts\\plot_physics_kernel.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.physics.grip import G_STD, apex_speed

# Placeholder vehicle params (a-priori bands, NOT fitted) -------------------
M = 800.0          # kg, synthetic
Q_L = 2.5          # kg/m, downforce group central a-priori
MU_SWEEP = (1.5, 1.6, 1.7)   # tyre-road friction a-priori band

# Suzuka reference radii (from the world module; geometry only) --------------
R_HAIRPIN = 20.7   # m, measured global |kappa| max
R_130R = 130.0     # m, published nominal

R = np.linspace(15.0, 400.0, 600)   # corner radius sweep [m]
kappa = 1.0 / R

fig, (axv, axe) = plt.subplots(1, 2, figsize=(14, 5.2))

# --- Validation: zero-downforce apex speed vs skidpad law ------------------
mu_v = 1.6
v_kernel = apex_speed(M, kappa, 0.0, mu=mu_v, q_l=0.0)
v_analytic = np.sqrt(mu_v * G_STD * R)
axv.plot(R, v_analytic * 3.6, "-", color="#1f77b4", lw=2,
         label="analytic  v = √(μ g R)")
axv.plot(R[::25], v_kernel[::25] * 3.6, "o", color="#d62728", ms=5,
         label="kernel apex_speed (q_l = 0)")
axv.set_xlabel("corner radius R  [m]")
axv.set_ylabel("apex speed  [km/h]")
axv.set_title(f"Validation: zero-downforce apex speed vs skidpad law (μ = {mu_v})")
axv.legend(loc="lower right")
axv.grid(True, alpha=0.3)

# --- Engineering: apex speed with downforce + flat-corner threshold --------
for mu in MU_SWEEP:
    v = apex_speed(M, kappa, 0.0, mu=mu, q_l=Q_L)
    v_kmh = np.where(np.isinf(v), np.nan, v * 3.6)
    axe.plot(R, v_kmh, "-", lw=1.8, label=f"μ = {mu}")
# flat-corner onset band: R* = m / (mu*q_l) across the mu sweep
R_star = [M / (mu * Q_L) for mu in MU_SWEEP]
axe.axvspan(min(R_star), max(R_star), color="#cccccc", alpha=0.45)
axe.text((min(R_star) + max(R_star)) / 2, 420,
         "flat-corner\nonset band\nR*≈%.0f–%.0f m" % (min(R_star), max(R_star)),
         fontsize=7.5, color="#555555", va="top", ha="center")
# zero-downforce reference (skidpad) for contrast
axe.plot(R, np.sqrt(1.6 * G_STD * R) * 3.6, ":", color="black", lw=1.2,
         alpha=0.6, label="μ=1.6, no downforce")
# Suzuka corner radii
for Rc, name in ((R_HAIRPIN, "hairpin"), (R_130R, "130R")):
    axe.axvline(Rc, color="#2ca02c", ls="-", lw=1.0, alpha=0.5)
    axe.text(Rc, axe.get_ylim()[1] * 0.0 + 40, f" {name}\n R={Rc:.0f} m",
             fontsize=7, color="#2ca02c", va="bottom", ha="left")
axe.set_xlabel("corner radius R  [m]")
axe.set_ylabel("apex speed  [km/h]")
axe.set_title("Engineering: downforce apex speed + flat-corner onset "
              "(q_l = %.1f, placeholder)" % Q_L)
axe.set_ylim(0, 450)
axe.legend(loc="upper left", fontsize=8)
axe.grid(True, alpha=0.3)

fig.tight_layout()
# Save next to this script (scripts/), not the caller's cwd, so the gitignore
# rule for scripts/*.png catches it regardless of where it is run from.
out_path = Path(__file__).resolve().parent / "plot_physics_kernel.png"
fig.savefig(out_path, dpi=130)
print(f"saved {out_path}")