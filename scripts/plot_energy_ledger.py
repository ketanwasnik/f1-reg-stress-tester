"""Energy-ledger graphs: SoC feasibility + H2 deploy-headroom (§4c constraints).

Reads the ledger constants from the rulebook (resolve_ledger) and draws (Rule 14):
  A (validation) : two deploy strategies on a synthetic v(s) -- a managed one
                   (deploy on straights, regen under braking, energy-matched so
                   it is periodic) and a full-deploy one -- with the SoC window
                   band shaded. The feasibility() verdict labels each: the
                   constraint logic correctly passes the managed strategy and
                   flags the full-deploy one for blowing the window.
  B (engineering): sustainable full-deploy seconds per lap vs recharge case
                   {8.5, 7, 4} MJ (qualifying: no +0.5, an LTCS), against the ~89 s lap -- the H2 headroom:
                   the car can deploy full for only a fraction of the lap.

No telemetry load; v(s) is synthetic and the lap time is the measured 2026 Japan
Q fastest-lap duration. Run:
  .venv\\Scripts\\python scripts\\plot_energy_ledger.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from stresstest.physics import ledger
from stresstest.rulebook.loader import load_rulebook

HERE = Path(__file__).resolve().parent
LAP_S = 88.8          # measured 2026 Japan Q fastest-lap duration (session 11249)
LAP_LEN_M = 5800.0    # Suzuka lap length (approx, for the synthetic s-grid)


def _synthetic_vs(n=600):
    """A plausible flying-lap speed profile v(s) [m/s]: fast with corner dips."""
    s = np.linspace(0.0, LAP_LEN_M, n)
    phase = 2 * np.pi * s / LAP_LEN_M
    dips = (0.6 * np.exp(-((phase - 1.2) ** 2) / 0.05)
            + 0.8 * np.exp(-((phase - 3.0) ** 2) / 0.04)
            + 0.5 * np.exp(-((phase - 4.8) ** 2) / 0.06))
    v = 92.0 - 70.0 * dips          # ~22 m/s in the tightest corner, ~92 on straights
    return s, np.clip(v, 18.0, 95.0)


def main():
    L = ledger.resolve_ledger(load_rulebook("r26"))   # quali (LTCS): base, no C5.2.10 iii bonus
    s, v = _synthetic_vs()

    # braking = where speed is dropping; straights = where it is high and steady
    dv = np.gradient(v, s)
    braking = dv < -0.003
    straight = (v > 75.0) & (np.abs(dv) < 0.002)

    # --- managed strategy: deploy on straights, regen under braking, energy-matched
    p_dep = np.where(straight, 180.0, 0.0)
    W_dep = ledger.deploy_energy_mj(p_dep, v, s)
    # size the braking regen power to exactly return W_dep (=> periodic)
    unit_rec_energy = ledger.energy_mj(braking.astype(float), v, s)  # MJ at 1 kW
    rec_kw = min(L.ersk_cap_kw, W_dep / max(unit_rec_energy, 1e-9))
    p_rec = np.where(braking, rec_kw, 0.0)
    E_managed = ledger.soc_trajectory_mj(L.window_mj, p_dep, p_rec, v, s)
    W_rec = ledger.recharge_energy_mj(p_rec, v, s)
    f_managed = ledger.feasibility(L, E_managed, W_rec)

    # --- full-deploy strategy: 350 kW everywhere, no regen (clearly infeasible)
    p_dep_full = np.full_like(s, L.ersk_cap_kw)
    E_full = ledger.soc_trajectory_mj(L.window_mj, p_dep_full, np.zeros_like(s), v, s)
    f_full = ledger.feasibility(L, E_full, 0.0)

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(14, 5.2))

    # Panel A: SoC trajectories vs the window band
    axA.axhspan(0.0, L.window_mj, color="0.85", alpha=0.6,
                label=f"SoC window {L.window_mj:.1f} MJ (C5.2.9)")
    axA.plot(s, E_managed, color="tab:green", lw=2,
             label=f"managed  (feasible={f_managed['all_ok']})")
    axA.plot(s, E_full, color="tab:red", lw=2,
             label=f"full deploy (window_ok={f_full['window_ok']})")
    axA.set_xlabel("arc length s  [m]")
    axA.set_ylabel("ES charge E(s)  [MJ]")
    axA.set_title("Validation: SoC trajectories vs window + feasibility verdict")
    axA.legend(loc="lower left", fontsize=8)
    axA.grid(True, alpha=0.3)

    # Panel B: full-deploy seconds per recharge case vs lap duration
    cases = list(ledger.RECHARGE_CASES)
    secs = [ledger.full_deploy_seconds(ledger.resolve_ledger(load_rulebook("r26"), c))
            for c in cases]
    labels = [f"{c}\n({ledger.resolve_ledger(load_rulebook('r26'), c).recharge_mj:.1f} MJ)"
              for c in cases]
    bars = axB.bar(labels, secs, color=["tab:blue", "tab:orange", "tab:red"], alpha=0.85)
    axB.axhline(LAP_S, color="black", ls="--", lw=1.5, label=f"lap ~{LAP_S:.0f} s")
    for b, sec in zip(bars, secs):
        axB.text(b.get_x() + b.get_width() / 2, sec + 1, f"{sec:.1f}s",
                 ha="center", fontsize=9)
    axB.set_ylabel("sustainable full-deploy time per lap  [s]")
    axB.set_title("Engineering: deploy headroom vs lap (H2 seed)")
    axB.legend(loc="upper right", fontsize=9)
    axB.grid(True, axis="y", alpha=0.3)

    fig.tight_layout()
    out = HERE / "plot_energy_ledger.png"
    fig.savefig(out, dpi=130)
    print(f"ledger (R26 quali): window {L.window_mj} MJ, recharge {L.recharge_mj} MJ, "
          f"cap {L.ersk_cap_kw} kW")
    print(f"managed strategy  : W_dep={W_dep:.2f} MJ, regen {rec_kw:.0f} kW, "
          f"excursion {ledger.soc_excursion_mj(E_managed):.2f} MJ, feasible={f_managed['all_ok']}")
    print(f"full deploy       : excursion {ledger.soc_excursion_mj(E_full):.1f} MJ, "
          f"window_ok={f_full['window_ok']}")
    print(f"full-deploy secs  : " + ", ".join(f"{c}={x:.1f}s" for c, x in zip(cases, secs))
          + f"  (lap ~{LAP_S:.0f}s)")
    print(f"wrote {out.name} into scripts/")


if __name__ == "__main__":
    main()