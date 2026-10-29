"""Gear-ratio fit from 2026 Japan quali telemetry (FITTED deferral C9.6.2).

N = k_g * v holds only under no slip, so braking and corner-exit samples are
filtered out and k_g is the median of N/v. Two graphs (Rule 14): the per-gear
median lines over the retained (non-braking) points with the braking points
greyed out (validation), and the resolved ratios with 95% CIs (engineering).

Run:  .venv\\Scripts\\python scripts\\plot_suzuka_gearing.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.physics.gearing import ROLLING_RADIUS_M, TYRE_OD_M, fit_gear_ratios
from stresstest.world.openf1 import load_car_data

HERE = Path(__file__).resolve().parent
YEAR, COUNTRY, SESSION = 2026, "Japan", "Qualifying"


def main():
    cd = load_car_data(YEAR, COUNTRY, SESSION)
    fits = fit_gear_ratios(cd.speed, cd.rpm, cd.n_gear, brake=cd.brake,
                           r_rolling=ROLLING_RADIUS_M)

    print(f"=== Gear ratios ({YEAR} {SESSION}, driver #{cd.driver_number}, OpenF1) ===")
    print(f"anchor: tyre OD {TYRE_OD_M*1000:.0f} mm -> r = {ROLLING_RADIUS_M:.3f} m (PUBLIC)")
    print(f"{'g':>2} {'k rpm/(m/s)':>12} {'G_g':>7} {'95% CI':>15} {'clean%':>7} "
          f"{'used/n':>11} {'speed km/h':>13}")
    for f in fits:
        print(f"{f.gear:>2} {f.k:>12.1f} {f.ratio:>7.3f} "
              f"[{f.ratio_lo:.3f},{f.ratio_hi:.3f}] {f.clean_frac*100:>6.0f}% "
              f"{f.n_used:>5}/{f.n:<5} {f.v_min_kmh:>5.0f}-{f.v_max_kmh:.0f}")

    v, N, g = cd.speed, cd.rpm, cd.n_gear
    brake = cd.brake
    vv = np.linspace(0, np.nanmax(v) * 1.02, 50)

    # --- VALIDATION: retained points + median lines; braking greyed out ---
    fig1, ax1 = plt.subplots(figsize=(10, 6))
    cmap = plt.get_cmap("viridis")
    braking = (brake >= 1.0) & (v > 60) & np.isfinite(N)
    ax1.scatter(v[braking], N[braking], s=3, alpha=0.12, color="0.6",
                label="braking (excluded)")
    for f in fits:
        col = cmap((f.gear - 1) / 7)
        m = (g == f.gear) & (brake < 1.0) & (v > 60) & np.isfinite(N)
        ax1.scatter(v[m], N[m], s=3, alpha=0.25, color=col)
        ax1.plot(vv, f.k * (vv / 3.6), lw=1.6, color=col,
                 label=f"g{f.gear}: clean {f.clean_frac*100:.0f}%")
    ax1.set_xlabel("speed (km/h)")
    ax1.set_ylabel("engine speed (rpm)")
    ax1.set_title("Gear fit \u2014 median N/v over no-slip points (validation)")
    ax1.legend(loc="best", fontsize=7, ncol=2)
    ax1.grid(True, alpha=0.3)
    out1 = HERE / "plot_suzuka_gearing_fit.png"
    fig1.savefig(out1, dpi=130, bbox_inches="tight")

    # --- ENGINEERING: resolved absolute ratios with 95% CI ---
    fig2, ax2 = plt.subplots(figsize=(8, 4.5))
    gears = [f.gear for f in fits]
    ratios = [f.ratio for f in fits]
    lo = [f.ratio - f.ratio_lo for f in fits]
    hi = [f.ratio_hi - f.ratio for f in fits]
    ax2.errorbar(gears, ratios, yerr=[lo, hi], fmt="o-", capsize=4, color="tab:blue")
    for f in fits:
        ax2.annotate(f"{f.ratio:.2f}", (f.gear, f.ratio), fontsize=8,
                     xytext=(4, 4), textcoords="offset points")
    ax2.set_xlabel("gear")
    ax2.set_ylabel("total ratio G_g (crank -> driveshaft)")
    ax2.set_title("Resolved gear ratios with 95% CI (engineering)  \u00b1 ~3-5% rolling radius")
    ax2.grid(True, alpha=0.3)
    out2 = HERE / "plot_suzuka_gearing_ratios.png"
    fig2.savefig(out2, dpi=130, bbox_inches="tight")

    print(f"\nwrote {out1.name} and {out2.name} into scripts/")


if __name__ == "__main__":
    main()