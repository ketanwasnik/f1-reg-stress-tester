"""Energy budget (C5.2.9 + C5.2.10) — validation and engineering graphs.

Reads the ENCODED R26 values. Validation: the recharge options and ES window.
Engineering: the H2 seed — full-deploy seconds per lap at the C5.2.7 cap under
each recharge regime, showing how cutting recharge forces clipping.

Requires matplotlib:
    .venv\\Scripts\\python -m pip install matplotlib
Run from the repo root:
    .venv\\Scripts\\python scripts\\plot_energy_budget_r26.py
Writes two PNGs into scripts/.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from stresstest.rulebook.loader import load_rulebook

OUT = Path(__file__).parent


def main() -> None:
    rb = load_rulebook("r26")
    window = rb["C5.2.9"].value
    rc = rb["C5.2.10"].value
    cap_mw = rb["C5.2.7"].value / 1000.0   # 0.35 MW

    regimes = [
        ("Base 8.5", rc["base"]),
        ("Reduced (i) 7", rc["reduced_i"]),
        ("Quali floor (ii) 4", rc["quali_floor_ii"]),
    ]

    # --- Rule 3: summary before plotting ------------------------------------
    print("R26 energy budget — summary")
    print(f"  C5.2.9 ES window           : {window:.1f} MJ")
    print(f"  C5.2.10 base / 7 / 4 / +0.5: {rc['base']}, {rc['reduced_i']}, "
          f"{rc['quali_floor_ii']}, {rc['overtake_bonus_iii']} MJ")
    print(f"  Full-deploy s/lap at {rb['C5.2.7'].value:.0f} kW:")
    for name, e in regimes:
        print(f"    {name:<22}: recharge-only {e / cap_mw:5.1f} s | "
              f"+window {(e + window) / cap_mw:5.1f} s")

    # --- Figure 1: VALIDATION — recharge options and ES window --------------
    fig1, ax = plt.subplots(figsize=(8.5, 5.0))
    names = ["base", "reduced_i", "quali_floor_ii"]
    vals = [rc[n] for n in names]
    xlab = ["Base\n8.5", "Reduced (i)\n7", "Quali floor (ii)\n4"]
    bars = ax.bar(xlab, vals, color=["#1f6feb", "#9a6700", "#d1242f"], alpha=0.85)
    ax.bar_label(bars, fmt="%.1f MJ", padding=3)
    # +0.5 Overtake bonus stacked on the base bar
    ax.bar(["Base\n8.5"], [rc["overtake_bonus_iii"]], bottom=[rc["base"]],
           color="#1a7f37", alpha=0.85, label="+0.5 (iii): TTCS laps only, B7.2.1 b v")
    ax.axhline(window, color="#8b949e", ls="--", lw=1.2,
               label=f"C5.2.9 ES window {window:.0f} MJ")
    ax.set_ylabel("Per-lap recharge limit (MJ)")
    ax.set_title("R26 recharge options + ES window — VALIDATION (C5.2.9, C5.2.10)")
    ax.grid(alpha=0.25, axis="y")
    ax.legend(loc="upper right", fontsize=8)
    fig1.tight_layout()
    fig1.savefig(OUT / "energy_budget_r26_validation.png", dpi=130)

    # --- Figure 2: ENGINEERING — H2 seed: full-deploy seconds per lap -------
    fig2, ax2 = plt.subplots(figsize=(8.5, 5.0))
    labels = [r[0] for r in regimes]
    rc_only = [r[1] / cap_mw for r in regimes]
    rc_win = [(r[1] + window) / cap_mw for r in regimes]
    x = np.arange(len(regimes))
    w = 0.38
    b1 = ax2.bar(x - w / 2, rc_only, w, color="#8b949e", alpha=0.85,
                 label="Recharge only")
    b2 = ax2.bar(x + w / 2, rc_win, w, color="#1f6feb", alpha=0.85,
                 label="Recharge + 4 MJ window")
    ax2.bar_label(b1, fmt="%.1f s", padding=3, fontsize=8)
    ax2.bar_label(b2, fmt="%.1f s", padding=3, fontsize=8)
    ax2.set_xticks(x, labels)
    ax2.set_ylabel("Max full-deploy time per lap (s) at 350 kW")
    ax2.set_title("R26 flat-out budget — ENGINEERING (H2 seed: less recharge = more clipping)")
    ax2.grid(alpha=0.25, axis="y")
    ax2.legend(loc="upper right", fontsize=9)
    fig2.tight_layout()
    fig2.savefig(OUT / "energy_budget_r26_engineering.png", dpi=130)

    print("\nSaved: energy_budget_r26_validation.png, "
          "energy_budget_r26_engineering.png")


if __name__ == "__main__":
    main()