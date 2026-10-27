"""R27 variant A1 — retained-R26-sector-taper deploy curves: validation +
engineering graphs.

Run:
    .venv\\Scripts\\python scripts\\plot_r27_a1_deploy.py

Writes two PNGs into the scripts/ folder (gitignored by the scripts*.png rule):
    scripts/a1_validation.png   — all four A1 modes vs their REG sources
    scripts/a1_engineering.png  — power-limited-sector deploy vs speed:
                                  A1 (R26 taper) vs r27 baseline (flat 250)

Prints a numeric summary and pass/fail booleans BEFORE plotting (Rule 3, 12).
No value is read here that is not already in the loaded rulebooks.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from stresstest.rulebook.loader import load_rulebook

OUT = Path(__file__).resolve().parent  # save next to this script -> scripts/


def eval_pw(curve: dict, x: np.ndarray) -> np.ndarray:
    """Piecewise-linear over a speed array, loader half-open convention."""
    y = np.full_like(x, np.nan, dtype=float)
    for seg in curve["segments"]:
        lo = -np.inf if seg["in_min"] is None else seg["in_min"]
        hi = np.inf if seg["in_max"] is None else seg["in_max"]
        m = (x >= lo) & (x < hi)
        y[m] = seg["slope"] * x[m] + seg["intercept"]
    return y


def r26_effective(rb26, mode, x):
    return np.minimum(eval_pw(rb26["C5.2.8"].value[mode], x), rb26["C5.2.7"].value)


def main() -> None:
    a1 = load_rulebook("r27_a1")
    r27 = load_rulebook("r27")
    r26 = load_rulebook("r26")
    a5 = load_rulebook("r27_a5")

    v = np.linspace(180.0, 365.0, 3701)  # 0.05 kph grid

    a1_c = a1["C5.2.8"].value
    r27_c = r27["C5.2.8"].value

    # --- numeric summary + pass/fail BEFORE plotting (Rule 3, Rule 12) -------
    act_a1 = eval_pw(a1_c["overtake_active"], v)
    ina_a1 = eval_pw(a1_c["overtake_inactive"], v)
    qua_a1 = eval_pw(a1_c["power_limited_quali"], v)
    sec_a1 = eval_pw(a1_c["power_limited_sector"], v)

    pass_active_flat = bool(np.max(np.abs(act_a1 - eval_pw(r27_c["overtake_active"], v))) < 1e-9)
    pass_inactive_flat = bool(np.max(np.abs(ina_a1 - eval_pw(r27_c["overtake_inactive"], v))) < 1e-9)
    pass_quali_flat = bool(np.max(np.abs(qua_a1 - eval_pw(r27_c["power_limited_quali"], v))) < 1e-9)

    sec_r26eff = r26_effective(r26, "power_limited_sector", v)
    sec_a5 = eval_pw(a5["C5.2.8"].value["power_limited_sector"], v)
    pass_sector_eq_r26 = bool(np.max(np.abs(sec_a1 - sec_r26eff)) < 1e-9)
    pass_sector_eq_a5 = bool(np.max(np.abs(sec_a1 - sec_a5)) < 1e-9)

    sec_base = eval_pw(r27_c["power_limited_sector"], v)   # flat 250
    sector_delta = sec_a1 - sec_base
    pass_sector_differs = bool(np.min(sector_delta) < -1e-9)        # drops below baseline
    pass_a1_never_exceeds = bool(np.max(sector_delta) <= 1e-9)      # never above it

    ceiling = a1["C5.2.7"].value  # 375
    all_vals = np.concatenate([eval_pw(c, v) for c in a1_c.values()])
    pass_clip_inert = bool(np.nanmax(all_vals) <= ceiling + 1e-9)

    def at(curve, speed):
        return float(eval_pw(curve, np.array([speed]))[0])

    print("R27 A1 deploy — construction summary (A1-narrow)")
    print(f"  overtake_active   @330 : {at(a1_c['overtake_active'],330):.1f} kW  (expect 350)")
    print(f"  overtake_inactive @330 : {at(a1_c['overtake_inactive'],330):.1f} kW  (expect 300)")
    print(f"  power_limited_quali@330: {at(a1_c['power_limited_quali'],330):.1f} kW  (expect 300)")
    print(f"  sector @300/330/342/345: "
          f"{at(a1_c['power_limited_sector'],300):.1f} / "
          f"{at(a1_c['power_limited_sector'],330):.1f} / "
          f"{at(a1_c['power_limited_sector'],342):.1f} / "
          f"{at(a1_c['power_limited_sector'],345):.1f} kW")
    print(f"  sector delta vs baseline @330/342/345: "
          f"{at(a1_c['power_limited_sector'],330)-250:.1f} / "
          f"{at(a1_c['power_limited_sector'],342)-250:.1f} / "
          f"{at(a1_c['power_limited_sector'],345)-250:.1f} kW")
    print(f"  max A1 deploy = {np.nanmax(all_vals):.1f} kW  (C5.2.7 ceiling {ceiling:.0f})")
    print("  PASS active==r27 flat 350     :", pass_active_flat)
    print("  PASS inactive==r27 flat 300   :", pass_inactive_flat)
    print("  PASS quali==r27 flat 300      :", pass_quali_flat)
    print("  PASS sector==R26 clause-iii   :", pass_sector_eq_r26)
    print("  PASS sector==A5 sector        :", pass_sector_eq_a5)
    print("  PASS sector differs from base :", pass_sector_differs)
    print("  PASS A1<=baseline in sector   :", pass_a1_never_exceeds)
    print("  PASS clip inert (<=375)       :", pass_clip_inert)
    overall = all([pass_active_flat, pass_inactive_flat, pass_quali_flat,
                   pass_sector_eq_r26, pass_sector_eq_a5, pass_sector_differs,
                   pass_a1_never_exceeds, pass_clip_inert])
    print("  OVERALL:", "PASS" if overall else "FAIL")

    # --- validation graph: all four A1 modes vs their REG sources -----------
    fig1, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(v, act_a1, color="#1f77b4", lw=2.2, label="A1 overtake-active (flat 350)")
    ax.plot(v, ina_a1, color="#2ca02c", lw=2.2, label="A1 overtake-inactive (flat 300)")
    ax.plot(v, sec_a1, color="#9467bd", lw=2.2, label="A1 power-limited-sector (R26 taper)")
    # REG sources as dashed overlays — should sit exactly on the A1 curves
    ax.plot(v, eval_pw(r27_c["overtake_active"], v), color="#111111", ls="--", lw=1.0,
            label="r27 flat caps (source)")
    ax.plot(v, eval_pw(r27_c["overtake_inactive"], v), color="#111111", ls="--", lw=1.0)
    ax.plot(v, sec_r26eff, color="#555555", ls=":", lw=1.2, label="R26 clause-iii (sector source)")
    ax.axhline(ceiling, color="#d62728", ls="-.", lw=1.0, alpha=0.6,
               label="C5.2.7 ceiling 375 kW")
    ax.fill_between(v, sec_base, sec_a1, where=(sec_a1 < sec_base),
                    color="#9467bd", alpha=0.10)
    ax.set_xlabel("car speed v (kph)")
    ax.set_ylabel("ERS-K deploy cap (kW)")
    ax.set_title("A1 validation — overtake/quali flat, sector reverts to R26 taper")
    ax.set_ylim(-15, 390)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")
    fig1.tight_layout()
    fig1.savefig(OUT / "a1_validation.png", dpi=130)

    # --- engineering graph: the ONLY mode A1 moves — the sector --------------
    fig2, ax2 = plt.subplots(figsize=(9, 5.5))
    ax2.plot(v, sec_a1, color="#9467bd", lw=2.4, label="A1 (black-text live: R26 taper)")
    ax2.plot(v, sec_base, color="#d62728", lw=2.4, label="r27 baseline (flat 250)")
    ax2.axvline(345.0, color="#888888", ls=":", lw=1.0, alpha=0.7)
    ax2.annotate("\u2265345 kph: \u2212250 kW\nA1 0 vs baseline 250",
                 xy=(345, 0), xytext=(298, 70),
                 arrowprops=dict(arrowstyle="->", color="#333333"), fontsize=9)
    ax2.fill_between(v, sec_a1, sec_base, where=(sec_base > sec_a1),
                     color="#d62728", alpha=0.08)
    ax2.set_xlabel("car speed v (kph)")
    ax2.set_ylabel("power-limited-sector ERS-K deploy cap (kW)")
    ax2.set_title("A1 engineering — is the R27 black-text sector taper live?")
    ax2.set_ylim(-15, 290)
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=9, loc="upper right")
    fig2.tight_layout()
    fig2.savefig(OUT / "a1_engineering.png", dpi=130)

    print(f"\nwrote {OUT / 'a1_validation.png'} and {OUT / 'a1_engineering.png'}")


if __name__ == "__main__":
    main()