"""Energy ledger: ES state-of-charge window + recharge budget (§4c constraints).

Pure functions / small dataclass (Rule 3). The powertrain module gives the
instantaneous deploy cap (§4b); this module adds the per-lap energy limits that
gate how much of that cap is actually usable -- the constraint box the Gate-1
collocation (§4c) optimises the deploy path inside.

State equation (arc length), ES stored DC-electrical energy E(s):
  dE/ds = (P_rec,DC - P_dep,DC) / v        [MJ/m = kW / ((m/s)*1000)]
Deploy depletes, recharge replenishes; energy per lap W = int P dt = int (P/v) ds.

Constraints (all REG, read from the rulebook -- not re-encoded here):
  1. SoC window (C5.2.9):   max_s E - min_s E <= window_mj  (4 R26 / 4.5 R27)
  2. Recharge budget (C5.2.10): W_rec <= recharge_mj  (8.5/7/4 swept; +0.5 TTCS only)
  3. Rate cap (C5.2.7):     P_rec, P_dep <= 350 kW (375 R27); recharge under braking
  5. Periodicity (model):   E(L) = E(0)  =>  W_dep = W_rec  (representative lap)
(4, the deploy cap, lives in powertrain.mguk_deploy_dc.)

Provenance: window_mj, recharge_mj, ersk_cap_kw are REG (from the rulebook); the
integrator and feasibility logic are DERIVED. The additional Recharge (+0.5 MJ,
C5.2.10 iii, "subject to the conditions specified in Article B7.2") does NOT
apply in Qualifying: B7.2.1 b v grants it only on a TTCS lap with Overtake enabled
and activated at the Control Line, and B7.2.1 b iii sets one per-lap maximum for
sessions other than TTCS. Qualifying is an LTCS (Section B, B4 / B4.3). The
earlier note here ("applies in Qualifying ... B7.2.2") is withdrawn (decision 32,
v20). References: regulation clauses C5.2.7/9/10; optimal-control
framing Perantoni & Limebeer 2014 (Veh. Sys. Dyn. 52(5)); Limebeer & Rao 2015.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

RECHARGE_CASES = ("base", "reduced_i", "quali_floor_ii")  # C5.2.10 base / i / ii


@dataclass(frozen=True)
class EnergyLedger:
    window_mj: float        # C5.2.9 max usable SoC spread                 REG
    recharge_mj: float      # C5.2.10 per-lap recharge budget (incl bonus) REG
    ersk_cap_kw: float      # C5.2.7 absolute ERS-K DC power ceiling       REG
    recharge_case: str      # which C5.2.10 reduction was applied
    overtake_bonus: bool    # whether the +0.5 MJ (iii) is included


def resolve_ledger(rb, recharge_case="base", overtake_bonus=False):
    """Read the ledger constants from a loaded rulebook (no re-encoding).

    recharge_case : 'base' (8.5), 'reduced_i' (7), or 'quali_floor_ii' (4) MJ
                    -- the per-event figure is unavailable (A6/D8), so it is
                    swept. overtake_bonus adds C5.2.10 iii (+0.5 MJ): only on a
                    TTCS (Race / Sprint) lap with Overtake enabled and activated at
                    the Control Line (B7.2.1 b v). False (default) for qualifying,
                    an LTCS (B4 / B4.3; one per-lap cap, B7.2.1 b iii).
    Raises ValueError on an unknown recharge_case.
    """
    if recharge_case not in RECHARGE_CASES:
        raise ValueError(f"recharge_case must be one of {RECHARGE_CASES}, "
                         f"got {recharge_case!r}")
    window = float(rb.values["C5.2.9"].value)
    r = rb.values["C5.2.10"].value
    budget = float(r[recharge_case])
    if overtake_bonus:
        budget += float(r["overtake_bonus_iii"])
    cap = float(rb.values["C5.2.7"].value)
    return EnergyLedger(window_mj=window, recharge_mj=budget, ersk_cap_kw=cap,
                        recharge_case=recharge_case, overtake_bonus=overtake_bonus)


def _trapz(f, x):
    """Trapezoidal integral of f over x (version-agnostic; avoids np.trapz name)."""
    f = np.asarray(f, float)
    x = np.asarray(x, float)
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(x)))


def energy_mj(p_kw, v_ms, s_m):
    """Energy int (P/v) ds [MJ] for a power channel P(s) [kW] over speed v(s)."""
    p = np.asarray(p_kw, float)
    v = np.asarray(v_ms, float)
    return _trapz(p / v / 1000.0, s_m)   # (kW/(m/s))/1000 = MJ/m


def deploy_energy_mj(p_deploy_kw, v_ms, s_m):
    """Per-lap deploy energy [MJ] = int (P_dep/v) ds."""
    return energy_mj(p_deploy_kw, v_ms, s_m)


def recharge_energy_mj(p_recharge_kw, v_ms, s_m):
    """Per-lap recharge energy [MJ] = int (P_rec/v) ds."""
    return energy_mj(p_recharge_kw, v_ms, s_m)


def soc_trajectory_mj(E0_mj, p_deploy_kw, p_recharge_kw, v_ms, s_m):
    """ES charge E(s) [MJ] = E0 + cumulative int (P_rec - P_dep)/v ds.

    Returns an array aligned to s_m (E[0] = E0_mj). Cumulative trapezoid.
    """
    p = np.asarray(p_recharge_kw, float) - np.asarray(p_deploy_kw, float)
    v = np.asarray(v_ms, float)
    s = np.asarray(s_m, float)
    integrand = p / v / 1000.0   # MJ/m
    step = 0.5 * (integrand[1:] + integrand[:-1]) * np.diff(s)
    return E0_mj + np.concatenate(([0.0], np.cumsum(step)))


def soc_excursion_mj(E_traj):
    """SoC window usage: max(E) - min(E) [MJ]. Compare to ledger.window_mj."""
    E = np.asarray(E_traj, float)
    return float(np.max(E) - np.min(E))


def full_deploy_seconds(ledger, deploy_kw=None):
    """A-priori: sustainable full-deploy time per lap [s] = recharge_mj / power.

    Periodic lap => deploy energy = recharge energy <= recharge_mj, so at a
    constant deploy power the sustainable deploy time is recharge_mj*1e3/power.
    Defaults to the 350 kW cap (ersk_cap_kw).
    """
    power = ledger.ersk_cap_kw if deploy_kw is None else float(deploy_kw)
    return ledger.recharge_mj * 1000.0 / power


def feasibility(ledger, E_traj, recharge_mj, *, periodic_tol_mj=0.1,
                window_tol_mj=1e-6, budget_tol_mj=1e-9):
    """Boolean ledger diagnostics (Rule 12) for a candidate (E_traj, recharge).

    window_ok   : SoC excursion within the C5.2.9 window.
    budget_ok   : recharge energy within the C5.2.10 budget.
    periodic_ok : E returns to its start within tolerance (sustainable lap).
    Returns a dict of flags plus all_ok.
    """
    window_ok = soc_excursion_mj(E_traj) <= ledger.window_mj + window_tol_mj
    budget_ok = recharge_mj <= ledger.recharge_mj + budget_tol_mj
    E = np.asarray(E_traj, float)
    periodic_ok = abs(float(E[-1] - E[0])) <= periodic_tol_mj
    return dict(window_ok=bool(window_ok), budget_ok=bool(budget_ok),
                periodic_ok=bool(periodic_ok),
                all_ok=bool(window_ok and budget_ok and periodic_ok))