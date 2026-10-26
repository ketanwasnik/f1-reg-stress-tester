"""R27 variant A5 deploy curves — validation + engineering graphs.

Run:
    .venv\\Scripts\\python scripts\\plot_r27_a5_deploy.py

Writes two PNGs into the scripts/ folder (gitignored by the scripts*.png rule):
    scripts/a5_validation.png   — A5 curves vs their REG sources (construction check)
    scripts/a5_engineering.png  — OT-active deploy vs speed: A5 / r27-flat / R26

Prints a numeric summary and pass/fail booleans BEFORE plotting (Rule 3).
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
    a5 = load_rulebook("r27_a5")
    r27 = load_rulebook("r27")
    r26 = load_rulebook("r26")

    v = np.linspace(180.0, 365.0, 3701)  # 0.05 kph grid

    a5_c = a5["C5.2.8"].value
    r27_c = r27["C5.2.8"].value

    # --- numeric summary + pass/fail BEFORE plotting (Rule 3, Rule 12) -------
    act_a5 = eval_pw(a5_c["overtake_active"], v)
    sec_a5 = eval_pw(a5_c["power_limited_sector"], v)
    act_r26eff = r26_effective(r26, "overtake_active", v)
    sec_r26eff = r26_effective(r26, "power_limited_sector", v)

    pass_active_eq_r26 = bool(np.max(np.abs(act_a5 - act_r26eff)) < 1e-9)
    pass_sector_eq_r26 = bool(np.max(np.abs(sec_a5 - sec_r26eff)) < 1e-9)

    ceiling = a5["C5.2.7"].value  # 375
    all_vals = np.concatenate([eval_pw(c, v) for c in a5_c.values()])
    pass_clip_inert = bool(np.nanmax(all_vals) <= ceiling + 1e-9)

    def at(curve, speed):
        return float(eval_pw(curve, np.array([speed]))[0])

    div_350 = at(r27_c["overtake_active"], 350.0) - at(a5_c["overtake_active"], 350.0)
    pass_divergence = bool(abs(div_350 - 250.0) < 1e-9)

    print("R27 A5 deploy — construction summary")
    print(f"  OT-active @350 kph:   A5={at(a5_c['overtake_active'],350):6.1f} kW   "
          f"r27-flat={at(r27_c['overtake_active'],350):6.1f} kW   "
          f"divergence={div_350:6.1f} kW")
    print(f"  OT-inactive @260/300/320: "
          f"{at(a5_c['overtake_inactive'],260):.1f} / "
          f"{at(a5_c['overtake_inactive'],300):.1f} / "
          f"{at(a5_c['overtake_inactive'],320):.1f} kW")
    print(f"  max A5 deploy = {np.nanmax(all_vals):.1f} kW  (C5.2.7 ceiling {ceiling:.0f})")
    print("  PASS active==R26_effective :", pass_active_eq_r26)
    print("  PASS sector==R26_effective :", pass_sector_eq_r26)
    print("  PASS clip inert (<=375)    :", pass_clip_inert)
    print("  PASS 350kph divergence=250 :", pass_divergence)
    overall = all([pass_active_eq_r26, pass_sector_eq_r26, pass_clip_inert, pass_divergence])
    print("  OVERALL:", "PASS" if overall else "FAIL")

    # --- validation graph ---------------------------------------------------
    fig1, ax = plt.subplots(figsize=(9, 5.5))
    ax.plot(v, act_a5, color="#1f77b4", lw=2.2, label="A5 overtake-active")
    ax.plot(v, eval_pw(a5_c["overtake_inactive"], v), color="#2ca02c", lw=2.2,
            label="A5 overtake-inactive")
    ax.plot(v, sec_a5, color="#9467bd", lw=2.2, label="A5 power-limited-sector")
    # REG sources as dashed overlays — should sit exactly on A5 where Fork B claims
    ax.plot(v, act_r26eff, color="#111111", ls="--", lw=1.1, label="R26 effective (active)")
    ax.plot(v, sec_r26eff, color="#555555", ls=":", lw=1.1, label="R26 effective (sector)")
    ax.axhline(ceiling, color="#d62728", ls="-.", lw=1.0, alpha=0.6,
               label="C5.2.7 ceiling 375 kW")
    ax.fill_between(v, 300.0, eval_pw(a5_c["overtake_inactive"], v),
                    where=(v < 300.0), color="#2ca02c", alpha=0.10)
    ax.set_xlabel("car speed v (kph)")
    ax.set_ylabel("ERS-K deploy cap (kW)")
    ax.set_title("A5 validation — shaped curves vs REG sources (Fork B)")
    ax.set_ylim(-15, 390)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")
    fig1.tight_layout()
    fig1.savefig(OUT / "a5_validation.png", dpi=130)

    # --- engineering graph --------------------------------------------------
    fig2, ax2 = plt.subplots(figsize=(9, 5.5))
    ax2.plot(v, act_a5, color="#1f77b4", lw=2.4, label="A5 (shaped, Fork B)")
    ax2.plot(v, eval_pw(r27_c["overtake_active"], v), color="#d62728", lw=2.4,
             label="r27 baseline (flat 350)")
    ax2.plot(v, r26_effective(r26, "overtake_active", v), color="#111111", ls="--",
             lw=1.6, label="R26 effective")
    ax2.axvline(350.0, color="#888888", ls=":", lw=1.0, alpha=0.7)
    ax2.annotate(f"350 kph: {div_350:.0f} kW gap\nA5 100 vs baseline 350",
                 xy=(350, 100), xytext=(300, 180),
                 arrowprops=dict(arrowstyle="->", color="#333333"), fontsize=9)
    ax2.fill_between(v, act_a5, eval_pw(r27_c["overtake_active"], v),
                     where=(eval_pw(r27_c["overtake_active"], v) > act_a5),
                     color="#d62728", alpha=0.08)
    ax2.set_xlabel("car speed v (kph)")
    ax2.set_ylabel("OT-active ERS-K deploy cap (kW)")
    ax2.set_title("A5 engineering — OT-active deploy: does DOC-111 reinstate the R26 cutoff?")
    ax2.set_ylim(-15, 390)
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=9, loc="lower left")
    fig2.tight_layout()
    fig2.savefig(OUT / "a5_engineering.png", dpi=130)

    print(f"\nwrote {OUT / 'a5_validation.png'} and {OUT / 'a5_engineering.png'}")


if __name__ == "__main__":
    main()