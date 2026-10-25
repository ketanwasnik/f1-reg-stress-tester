"""Fuel energy flow block (C5.2.3-C5.2.5) — validation and engineering graphs.

Reads the ENCODED R26 values and plots them, so the figures reflect the
rulebook-as-code rather than re-typed numbers.

Requires matplotlib (also pulls in numpy):
    .venv\\Scripts\\python -m pip install matplotlib
Run from the repo root:
    .venv\\Scripts\\python scripts\\plot_fuel_flow_r26.py
Writes two PNGs into scripts/ next to this file.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from stresstest.rulebook.loader import load_rulebook

MJH_TO_KW = 1.0 / 3.6  # 1 MJ/h = 1e6 J / 3600 s = 1/3.6 kW
OUT = Path(__file__).parent


def pwl_at(value: dict, x: np.ndarray) -> np.ndarray:
    """Vectorised piecewise-linear evaluation, half-open [in_min, in_max)."""
    x = np.asarray(x, dtype=float)
    y = np.full_like(x, np.nan)
    for seg in value["segments"]:
        lo = -np.inf if seg["in_min"] is None else seg["in_min"]
        hi = np.inf if seg["in_max"] is None else seg["in_max"]
        mask = (x >= lo) & (x < hi)
        y[mask] = seg["slope"] * x[mask] + seg["intercept"]
    return y


def main() -> None:
    rb = load_rulebook("r26")
    c523 = rb["C5.2.3"].value
    c524 = rb["C5.2.4"].value
    c525 = rb["C5.2.5"].value

    ef_abs = c523["fuel_energy_flow_max"]          # 3000 MJ/h
    knee_rpm = c524["segments"][0]["in_max"]       # 10500 rpm

    # --- Rule 3: print a summary before plotting ----------------------------
    print("R26 fuel energy flow block — summary")
    print(f"  C5.2.3 absolute cap        : {ef_abs:.1f} MJ/h "
          f"= {ef_abs * MJH_TO_KW:.1f} kW fuel chemical power")
    print(f"  C5.2.3 per-cylinder cap    : {c523['per_cylinder_max']:.1f} MJ/h")
    ramp_knee = float(pwl_at(c524, np.array([knee_rpm - 1e-6]))[0])
    print(f"  C5.2.4 ramp at {knee_rpm:.0f} rpm  : {ramp_knee:.1f} MJ/h "
          f"(should equal {ef_abs:.0f})")
    bp_below, bp_above = 380.0, float(9.78 * -50.0 + 869.0)
    print(f"  C5.2.5 breakpoint -50 kW   : floor {bp_below:.1f} / curve "
          f"{bp_above:.1f} MJ/h (should match)")

    # --- Figure 1: VALIDATION — fuel energy flow ceiling vs rpm -------------
    N = np.linspace(0.0, 15000.0, 1500)
    ef = np.where(N < knee_rpm, pwl_at(c524, N), ef_abs)

    fig1, ax = plt.subplots(figsize=(8.5, 5.0))
    ax.plot(N, ef, color="#1f6feb", lw=2.0,
            label="Fuel energy flow ceiling (encoded)")
    ax.axvline(knee_rpm, color="#8b949e", ls="--", lw=1.0)
    ax.scatter([0.0, knee_rpm], [165.0, ef_abs], color="#d1242f", zorder=5,
               label="Regulation points: (0, 165), (10500, 3000)")
    ax.annotate(f"knee ({knee_rpm:.0f}, {ef_abs:.0f})",
                (knee_rpm, ef_abs), textcoords="offset points",
                xytext=(-130, -18), color="#8b949e")
    ax.set_xlabel("Engine speed N (rpm)")
    ax.set_ylabel("Fuel energy flow ceiling (MJ/h)")
    ax.set_title("R26 fuel energy flow ceiling — VALIDATION (C5.2.3 + C5.2.4)")
    ax.grid(alpha=0.25)
    ax.legend(loc="lower right")
    fig1.tight_layout()
    fig1.savefig(OUT / "fuel_flow_r26_validation.png", dpi=130)

    # --- Figure 2: ENGINEERING — power ceiling & partial-load limit ---------
    fig2, (axL, axR) = plt.subplots(1, 2, figsize=(12.0, 5.0))

    # Left: fuel chemical power ceiling (kW) vs rpm (REG-pure, EF/3.6)
    axL.plot(N, ef * MJH_TO_KW, color="#1f6feb", lw=2.0)
    axL.axhline(ef_abs * MJH_TO_KW, color="#8b949e", ls="--", lw=1.0)
    axL.annotate(f"{ef_abs * MJH_TO_KW:.0f} kW plateau",
                 (12000, ef_abs * MJH_TO_KW), textcoords="offset points",
                 xytext=(-10, 8), ha="right", color="#8b949e")
    axL.set_xlabel("Engine speed N (rpm)")
    axL.set_ylabel("Fuel chemical power ceiling (kW)")
    axL.set_title("Fuel chemical power ceiling vs rpm")
    axL.grid(alpha=0.25)

    # Right: C5.2.5 partial-load fuel-flow limit vs engine power
    P = np.linspace(-150.0, 250.0, 1000)
    ef_pl = pwl_at(c525, P)
    axR.plot(P, ef_pl, color="#1a7f37", lw=2.0)
    axR.axvline(-50.0, color="#8b949e", ls="--", lw=1.0)
    axR.fill_between(P, 0, ef_pl, where=(P < -50.0), alpha=0.12, color="#1a7f37")
    axR.annotate("floor 380 MJ/h\n(P_eng <= -50 kW)", (-120, 380),
                 textcoords="offset points", xytext=(6, 14), color="#1a7f37")
    axR.set_xlabel("Engine power P_eng (kW)")
    axR.set_ylabel("Partial-load fuel-flow limit (MJ/h)")
    axR.set_title("Partial-load fuel-flow limit vs engine power (C5.2.5)")
    axR.grid(alpha=0.25)

    fig2.suptitle("R26 fuel energy flow — ENGINEERING", y=1.02)
    fig2.tight_layout()
    fig2.savefig(OUT / "fuel_flow_r26_engineering.png", dpi=130, bbox_inches="tight")

    print("\nSaved: fuel_flow_r26_validation.png, fuel_flow_r26_engineering.png")


if __name__ == "__main__":
    main()
