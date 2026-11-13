"""Powertrain force: ICE fuel-flow power + MGU-K deploy, combined to F_drive.

The REG values (fuel-flow curve C5.2.3/4, ERS absolute cap C5.2.7, deploy curves
C5.2.8) are read from a loaded rulebook version and passed in as plain values;
this module does NOT re-encode them (Rule 23; 'do not re-encode'). Per the
rulebook design ('store-raw-clip-in-physics') the physics layer owns: evaluating
the piecewise_linear curves, and applying the min clips (fuel line vs ceiling,
deploy curve vs the C5.2.7 cap).

Physics the rulebook does not hold (added here):
  eta_th   ICE brake thermal efficiency. ASSUMED-anchored 0.45 (public 2026 ICE
           peak ~350-400 kW / reg fuel-flow 833 kW); sweep {0.42, 0.45, 0.48}.
  eff_corr 0.97 DC<->mechanical correction, REG C5.2.21 -- NOT present in the
           rulebook YAML, so supplied here with its REG default (a candidate to
           move into the rulebook; see the module note / handover).
  eta_dt   driveline efficiency, crank->wheel. ASSUMED 0.95 (Gillespie Ch.2).

N = k_g * v  (k_g FITTED, gearing; v in m/s -> N in rpm). Force assembly
(§4a/§4b derivation):
  F_drive = eta_dt * (P_ICE + P_K_mech) / v ,
  P_K_mech = eff_corr * P_K_DC          deploy  (P_K_DC >= 0; DC -> mechanical)
           = P_K_DC / eff_corr          harvest (P_K_DC <  0; mechanical -> DC)
C5.2.21 applies 0.97 "or its inverse where appropriate": in harvest the DC power
is the OUTPUT, so the crank gives up |P_K_DC|/0.97 to deliver |P_K_DC| at the bus
(the same asymmetry as the C5.2.11 torque-cap tables). Equivalently
  P_K_mech = eff_corr * P_K_DC - (1/eff_corr - eff_corr) * max(-P_K_DC, 0).

Unit care: fuel curve input N is rpm; deploy curve input v is KPH (as stored);
drive_force uses v in M/S. Each function names its unit.
"""
from __future__ import annotations

import numpy as np

ETA_TH_DEFAULT = 0.45        # ASSUMED-anchored; sweep {0.42, 0.45, 0.48}
ETA_DT_DEFAULT = 0.95        # ASSUMED (Gillespie Ch.2)
EFF_CORR_C5_2_21 = 0.97      # REG C5.2.21 (absent from rulebook YAML; see note)
_MJ_PER_H_TO_W = 1.0e6 / 3600.0


def eval_piecewise(curve, x):
    """Evaluate a rulebook piecewise_linear curve dict at x (scalar or array).

    curve = {"segments": [{in_min, in_max, slope, intercept}, ...]}; output =
    slope*x + intercept over the half-open range [in_min, in_max) (None =
    unbounded). For x above the top segment's range, the top segment is
    extrapolated -- used by the C5.2.4 fuel line above 10500 rpm, which is then
    clipped by the C5.2.3 ceiling. Returns a float for scalar x, else an array.
    """
    x_arr = np.atleast_1d(np.asarray(x, float))
    out = np.full(x_arr.shape, np.nan)
    assigned = np.zeros(x_arr.shape, bool)
    for seg in curve["segments"]:
        lo = -np.inf if seg["in_min"] is None else seg["in_min"]
        hi = np.inf if seg["in_max"] is None else seg["in_max"]
        m = (x_arr >= lo) & (x_arr < hi) & ~assigned
        out[m] = seg["slope"] * x_arr[m] + seg["intercept"]
        assigned |= m
    if not assigned.all():  # extrapolate the top segment (fuel line above range)
        top = max(curve["segments"],
                  key=lambda s: (np.inf if s["in_max"] is None else s["in_max"]))
        m = ~assigned
        out[m] = top["slope"] * x_arr[m] + top["intercept"]
    return out[0] if np.asarray(x).ndim == 0 else out


def fuel_energy_flow_max(N, fuel_curve, fuel_ceiling_mj_h):
    """EF_max(N) = min(C5.2.4 line, C5.2.3 ceiling) [MJ/h]. N in rpm (REG)."""
    return np.minimum(eval_piecewise(fuel_curve, N), fuel_ceiling_mj_h)


def ice_power(N, fuel_curve, fuel_ceiling_mj_h, eta_th=ETA_TH_DEFAULT):
    """ICE brake power [W] = eta_th * (EF_max * 1e6/3600). N in rpm."""
    return eta_th * fuel_energy_flow_max(N, fuel_curve, fuel_ceiling_mj_h) * _MJ_PER_H_TO_W


def mguk_deploy_dc(v_kph, deploy_curve, abs_cap_kw):
    """MGU-K DC deploy cap [kW] = min(raw C5.2.8 curve, C5.2.7 cap), floored at 0.

    v_kph in KPH (the stored curve's input unit). The raw curve exceeds the cap
    at low speed (store-raw-clip in physics); the reg curves already zero out at
    high speed, and the 0 floor guards against any numerical negative.
    """
    raw = eval_piecewise(deploy_curve, v_kph)
    return np.clip(np.minimum(raw, abs_cap_kw), 0.0, None)


def drive_force(v_ms, p_ice_w, p_k_dc_kw, eta_dt=ETA_DT_DEFAULT,
                eff_corr=EFF_CORR_C5_2_21):
    """Wheel tractive force [N] = eta_dt*(P_ICE + P_K_mech)/v.

    v_ms in m/s; p_ice_w in W; p_k_dc_kw in kW (signed: + deploy, - harvest). The
    MGU-K DC power is converted to crank power by C5.2.21 before summing: deploy
    eff_corr*P_K_DC, harvest P_K_DC/eff_corr (module docstring). Exact (no
    smoothing); for P_K_DC >= 0 the result is bit-identical to the deploy-only form.
    """
    p_k = np.asarray(p_k_dc_kw, float)
    p_mech = np.where(p_k >= 0.0, eff_corr * p_k, p_k / eff_corr) * 1.0e3
    p_wheel = eta_dt * (p_ice_w + p_mech)
    out = p_wheel / v_ms
    return float(out) if np.ndim(out) == 0 else out


def engine_speed(v_ms, k_g):
    """Engine speed N [rpm] = k_g * v, with k_g in rpm per (m/s) (gearing)."""
    return k_g * np.asarray(v_ms, float)