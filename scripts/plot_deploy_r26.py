"""ERS-K deploy caps (C5.2.7 + C5.2.8) — validation and engineering graphs.

Reads the ENCODED R26 values and applies the C5.2.7 clip, so the figures reflect
the rulebook-as-code and the store-raw-clip-in-physics decision.

Requires matplotlib:
    .venv\\Scripts\\python -m pip install matplotlib
Run from the repo root:
    .venv\\Scripts\\python scripts\\plot_deploy_r26.py
Writes two PNGs into scripts/.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from stresstest.rulebook.loader import load_rulebook

OUT = Path(__file__).parent


def pwl_at(curve: dict, x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    y = np.full_like(x, np.nan)
    for seg in curve["segments"]:
        lo = -np.inf if seg["in_min"] is None else seg["in_min"]
        hi = np.inf if seg["in_max"] is None else seg["in_max"]
        mask = (x >= lo) & (x < hi)
        y[mask] = seg["slope"] * x[mask] + seg["intercept"]
    return y


def main() -> None:
    rb = load_rulebook("r26")
    cap = rb["C5.2.7"].value
    curves = rb["C5.2.8"].value

    v = np.linspace(0.0, 360.0, 3601)
    raw = {s: pwl_at(curves[s], v) for s in curves}
    eff = {s: np.minimum(raw[s], cap) for s in curves}

    # knees: raw curve meets the cap
    knee_inactive = (1800.0 - cap) / 5.0       # 290.0
    knee_active = (7100.0 - cap) / 20.0        # 337.5
    at330 = {s: float(np.minimum(pwl_at(curves[s], np.array([330.0]))[0], cap))
             for s in curves}

    # --- Rule 3: summary before plotting ------------------------------------
    print("R26 ERS-K deploy caps — summary")
    print(f"  C5.2.7 absolute cap            : {cap:.1f} kW")
    print(f"  OT-inactive knee (raw=cap)     : {knee_inactive:.1f} kph")
    print(f"  OT-active   knee (raw=cap)     : {knee_active:.1f} kph")
    print(f"  Deploy at 330 kph: inactive {at330['overtake_inactive']:.1f} kW, "
          f"active {at330['overtake_active']:.1f} kW, "
          f"gap {at330['overtake_active'] - at330['overtake_inactive']:.1f} kW")

    labels = {
        "overtake_inactive": "Overtake NOT active (C5.2.8 i)",
        "overtake_active": "Overtake active (C5.2.8 ii)",
        "power_limited_sector": "Power-limited sector (C5.2.8 iii)",
    }
    colors = {
        "overtake_inactive": "#d1242f",
        "overtake_active": "#1a7f37",
        "power_limited_sector": "#9a6700",
    }

    # --- Figure 1: VALIDATION — raw vs clipped ------------------------------
    fig1, ax = plt.subplots(figsize=(9.0, 5.5))
    for s in curves:
        ax.plot(v, raw[s], color=colors[s], ls=":", lw=1.0, alpha=0.6)
        ax.plot(v, eff[s], color=colors[s], lw=2.0, label=labels[s])
    ax.axhline(cap, color="#8b949e", ls="--", lw=1.0, label=f"C5.2.7 cap {cap:.0f} kW")
    ax.scatter([knee_inactive, knee_active], [cap, cap], color="#1f6feb",
               zorder=5, label="Clipped knees (290, 337.5 kph)")
    ax.set_ylim(0, 420)
    ax.set_xlabel("Car speed v (kph)")
    ax.set_ylabel("Deploy power cap (kW)")
    ax.set_title("R26 ERS-K deploy caps — VALIDATION (dotted = raw, solid = clipped)")
    ax.grid(alpha=0.25)
    ax.legend(loc="lower left", fontsize=8)
    fig1.tight_layout()
    fig1.savefig(OUT / "deploy_r26_validation.png", dpi=130)

    # --- Figure 2: ENGINEERING — the 330 kph Overtake asymmetry -------------
    fig2, ax2 = plt.subplots(figsize=(9.0, 5.5))
    for s in ("overtake_inactive", "overtake_active"):
        ax2.plot(v, eff[s], color=colors[s], lw=2.0, label=labels[s])
    lo = at330["overtake_inactive"]
    hi = at330["overtake_active"]
    ax2.axvline(330.0, color="#8b949e", ls="--", lw=1.0)
    ax2.fill_between([328, 332], lo, hi, alpha=0.20, color="#1f6feb")
    ax2.annotate(f"200 kW gap at 330 kph\n({lo:.0f} vs {hi:.0f} kW)",
                 (330.0, (lo + hi) / 2), textcoords="offset points",
                 xytext=(-165, -6), color="#1f6feb")
    ax2.scatter([330.0, 330.0], [lo, hi], color="#1f6feb", zorder=5)
    ax2.set_ylim(0, 420)
    ax2.set_xlim(250, 360)
    ax2.set_xlabel("Car speed v (kph)")
    ax2.set_ylabel("Effective deploy cap (kW)")
    ax2.set_title("R26 Overtake deploy asymmetry — ENGINEERING (H1 mechanism)")
    ax2.grid(alpha=0.25)
    ax2.legend(loc="upper right", fontsize=9)
    fig2.tight_layout()
    fig2.savefig(OUT / "deploy_r26_engineering.png", dpi=130)

    print("\nSaved: deploy_r26_validation.png, deploy_r26_engineering.png")


if __name__ == "__main__":
    main()