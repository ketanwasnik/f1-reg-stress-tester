"""Powertrain validation + engineering graphs (module 4, §4a/§4b).

Reads REG values from the rulebook via the real loader (no re-encoding), then
uses physics/powertrain.py to draw:
  A (validation) : fuel energy flow EF(N) for R26 & R27 -- the C5.2.4 line
                   meeting the C5.2.3 ceiling exactly at 10500 rpm.
  B (engineering): ICE brake power P_ICE(N) with the eta_th sweep band
                   {0.42, 0.45, 0.48}, peaks annotated -- the one assumption's
                   sensitivity made visible.
  C (engineering): MGU-K deploy cap vs speed, OT-active, R26 vs R27 vs R27_A5 --
                   the H1 divergence (R27 holds flat where R26/A5 taper to 0).

Run:  .venv\\Scripts\\python scripts\\plot_powertrain.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.physics import powertrain as pt
from stresstest.rulebook.loader import load_rulebook

HERE = Path(__file__).resolve().parent
ETA_TH_SWEEP = (0.42, 0.45, 0.48)


def _fuel(rb):
    return rb.values["C5.2.4"].value, rb.values["C5.2.3"].value["fuel_energy_flow_max"]


def main():
    r26 = load_rulebook("r26")
    r27 = load_rulebook("r27")

    N = np.linspace(4000.0, 13000.0, 900)
    fig, (axA, axB, axC) = plt.subplots(1, 3, figsize=(18, 5.2))

    # --- A: fuel energy flow EF(N) ---
    for rb, col, lab in ((r26, "tab:blue", "R26"), (r27, "tab:orange", "R27")):
        curve, ceil = _fuel(rb)
        ef = pt.fuel_energy_flow_max(N, curve, ceil)
        axA.plot(N, ef, color=col, lw=2, label=f"{lab}  EF_max")
        axA.axhline(ceil, color=col, ls=":", lw=1, alpha=0.6)
    axA.axvline(10500, color="grey", ls="--", lw=1, alpha=0.7, label="10500 rpm knee")
    axA.set_xlabel("engine speed N  [rpm]")
    axA.set_ylabel("fuel energy flow  [MJ/h]")
    axA.set_title("Validation: EF(N) line meets ceiling at 10500 rpm")
    axA.legend(loc="lower right", fontsize=8)
    axA.grid(True, alpha=0.3)

    # --- B: ICE power with eta_th band ---
    for rb, base_col, lab in ((r26, "Blues", "R26"), (r27, "Oranges", "R27")):
        curve, ceil = _fuel(rb)
        shades = plt.get_cmap(base_col)(np.linspace(0.5, 0.85, len(ETA_TH_SWEEP)))
        for eta, sh in zip(ETA_TH_SWEEP, shades):
            p = pt.ice_power(N, curve, ceil, eta_th=eta) / 1e3  # kW
            axB.plot(N, p, color=sh, lw=1.6,
                     label=f"{lab}  ηth={eta}")
        peak = pt.ice_power(13000.0, curve, ceil, eta_th=0.45) / 1e3
        axB.annotate(f"{lab} peak {peak:.0f} kW (ηth=0.45)",
                     (12990, peak), fontsize=7, ha="right", va="bottom")
    axB.set_xlabel("engine speed N  [rpm]")
    axB.set_ylabel("ICE brake power  [kW]")
    axB.set_title("Engineering: P_ICE(N) with ηth sweep {0.42, 0.45, 0.48}")
    axB.legend(loc="upper left", fontsize=7, ncol=2)
    axB.grid(True, alpha=0.3)

    # --- C: combined available wheel power vs speed (ICE ceiling + OT deploy) ---
    # Straight-line envelope: engine at/above 10500 rpm -> ICE at its ceiling,
    # plus the speed-dependent MGU-K OT-active deploy, through the driveline.
    v = np.linspace(100.0, 400.0, 900)
    for rb, col, lab in ((r26, "tab:blue", "R26"), (r27, "tab:orange", "R27")):
        curve, ceil = _fuel(rb)
        p_ice_max = pt.ice_power(11000.0, curve, ceil, eta_th=0.45)      # W, ceiling
        dep = pt.mguk_deploy_dc(v, rb.values["C5.2.8"].value["overtake_active"],
                                rb.values["C5.2.7"].value)               # kW
        p_wheel = pt.ETA_DT_DEFAULT * (p_ice_max + pt.EFF_CORR_C5_2_21 * dep * 1e3) / 1e3
        axC.plot(v, p_wheel, color=col, lw=2, label=f"{lab}  ICE ceiling + OT deploy")
    axC.axvline(329, color="grey", ls=":", lw=1, alpha=0.7, label="Suzuka top ~329 kph")
    axC.plot(329, 679, "k*", ms=11, label="a-priori 679 kW")
    axC.set_xlabel("car speed  [kph]")
    axC.set_ylabel("available wheel power  [kW]")
    axC.set_title("Engineering: straight-line wheel power (ICE ceiling + deploy)")
    axC.legend(loc="lower left", fontsize=8)
    axC.grid(True, alpha=0.3)

    fig.tight_layout()
    out = HERE / "plot_powertrain.png"
    fig.savefig(out, dpi=130)
    print(f"wrote {out.name} into scripts/")
    for lab, rb in (("R26", r26), ("R27", r27)):
        curve, ceil = _fuel(rb)
        print(f"{lab}: EF(10500)={pt.fuel_energy_flow_max(10500.0, curve, ceil):.0f} MJ/h, "
              f"P_ICE_peak(0.45)={pt.ice_power(13000.0, curve, ceil, 0.45)/1e3:.1f} kW")


if __name__ == "__main__":
    main()