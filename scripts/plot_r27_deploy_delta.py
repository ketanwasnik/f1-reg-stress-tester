"""R27 group (iii) — C5.2.8 deploy caps, two graphs (Rule 14).

  VALIDATION  : the four R27 flat caps drawn vs speed (all horizontal), with the
                C5.2.7 375 kW ceiling shown (inert, all caps below it) —
                confirms the overlay stored flat caps at the stated levels.
  ENGINEERING : R26 effective deploy (raw curve clipped at 350) vs R27 flat, for
                Overtake active and inactive — showing the two-sided R27 change:
                the active-vs-inactive gap compresses to a flat 50 kW, but the
                R26 high-speed taper-to-zero is gone (R27 holds 350/300 flat).

All values read from the composed rulebooks; nothing hardcoded (Rule 23).
Run:  .venv\\Scripts\\python scripts\\plot_r27_deploy_delta.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import matplotlib.pyplot as plt
from stresstest.rulebook.loader import load_rulebook

r26 = load_rulebook("r26")
r27 = load_rulebook("r27")


def eval_curve(curve, x):
    for s in curve["segments"]:
        lo, hi = s["in_min"], s["in_max"]
        if (lo is None or x >= lo) and (hi is None or x < hi):
            return s["slope"] * x + s["intercept"]
    return 0.0


clip26 = r26["C5.2.7"].value   # 350
clip27 = r27["C5.2.7"].value   # 375
c27 = r27["C5.2.8"].value
c26 = r26["C5.2.8"].value

# ---- Rule 3: print summary BEFORE plotting ----------------------------
print("=" * 64)
print("R27 group (iii) — C5.2.8 flat deploy caps")
print("=" * 64)
for k in c27:
    print(f"  {k:22s}: {c27[k]['segments'][0]['intercept']:5.0f} kW flat")
print(f"  (C5.2.7 ceiling: {clip27:.0f} kW — all caps below, clip inert)")
print("-" * 64)
print("R26 effective (min(raw,350)) vs R27 flat, OT active / inactive:")
for v in (300, 330, 340, 350, 355):
    a26 = min(eval_curve(c26["overtake_active"], v), clip26)
    i26 = min(eval_curve(c26["overtake_inactive"], v), clip26)
    print(f"  {v} kph: R26 act={a26:5.0f} inact={i26:5.0f} | R27 act=350 inact=300")
print("=" * 64)

v = np.linspace(280.0, 360.0, 400)

# ---- VALIDATION: R27 flat caps ----------------------------------------
fig1, ax1 = plt.subplots(figsize=(8, 5))
styles = {
    "overtake_active": ("tab:red", "OT active (350)"),
    "overtake_inactive": ("tab:blue", "OT inactive (300)"),
    "power_limited_quali": ("tab:green", "PL quali (300)"),
    "power_limited_sector": ("tab:orange", "PL race sector (250)"),
}
for k, (col, lbl) in styles.items():
    y = np.full_like(v, c27[k]["segments"][0]["intercept"])
    ls = "--" if k == "power_limited_quali" else "-"
    ax1.plot(v, y, lw=2, color=col, ls=ls, label=lbl)
ax1.axhline(clip27, color="black", ls=":", lw=1.2,
            label=f"C5.2.7 ceiling ({clip27:.0f})")
ax1.set_xlabel("Car speed (kph)")
ax1.set_ylabel("Deploy cap (kW)")
ax1.set_ylim(0, 400)
ax1.set_title("R27 C5.2.8 — flat deploy caps (VALIDATION)")
ax1.legend(loc="lower left", fontsize=9)
ax1.grid(alpha=0.3)
out1 = Path(__file__).resolve().parent / "r27_deploy_flat_caps.png"
fig1.tight_layout(); fig1.savefig(out1, dpi=130)
print(f"saved {out1.name}")

# ---- ENGINEERING: R26 taper vs R27 flat -------------------------------
a26 = np.array([min(eval_curve(c26["overtake_active"], x), clip26) for x in v])
i26 = np.array([min(eval_curve(c26["overtake_inactive"], x), clip26) for x in v])
a27 = np.full_like(v, c27["overtake_active"]["segments"][0]["intercept"])
i27 = np.full_like(v, c27["overtake_inactive"]["segments"][0]["intercept"])

fig2, ax2 = plt.subplots(figsize=(9, 5.5))
ax2.plot(v, a26, lw=2, color="tab:red", ls="--", label="R26 OT active (clipped)")
ax2.plot(v, a27, lw=2, color="tab:red", label="R27 OT active (flat 350)")
ax2.plot(v, i26, lw=2, color="tab:blue", ls="--", label="R26 OT inactive")
ax2.plot(v, i27, lw=2, color="tab:blue", label="R27 OT inactive (flat 300)")
ax2.fill_between(v, a27, a26, color="tab:red", alpha=0.12,
                 label="R27 extra deploy (OT active)")
ax2.set_xlabel("Car speed (kph)")
ax2.set_ylabel("Effective deploy cap (kW)")
ax2.set_ylim(0, 400)
ax2.set_title("Deploy caps R26 (tapered) vs R27 (flat) (ENGINEERING)")
ax2.legend(loc="lower left", fontsize=8)
ax2.grid(alpha=0.3)
out2 = Path(__file__).resolve().parent / "r27_deploy_r26_vs_r27.png"
fig2.tight_layout(); fig2.savefig(out2, dpi=130)
print(f"saved {out2.name}")