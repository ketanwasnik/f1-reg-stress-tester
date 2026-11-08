"""Gear selection: road speed v -> gear -> engine speed N for the QSS core.

Pure functions / small dataclass (Rule 3: no I/O, no plotting). Supplies the
engine speed the powertrain module needs: P_ICE depends on N via the fuel-flow
curve (§4a), and N = k_g*v depends on which gear the car is in. This module is
the gear(v) map.

Derivation (Gillespie, Fundamentals of Vehicle Dynamics 1992, Ch.2; k_g reused
from the gearing fit, FITTED C9.6.2):
  N = k_g * v,  k_g = 30*G_g/(pi*r) [rpm per m/s],  k_1 > k_2 > ... > k_8.
On a flat-out lap the driver upshifts at the rev limit N_lim, so at speed v the
car is in the lowest-numbered gear that keeps N under the limiter:
  gear(v) = min{ g : k_g*v <= N_lim },  clamped to the top gear above its limit.
This equals the force-optimal gear: available force F = eta_dt(P_ICE(N) +
0.97*P_K(v))/v, P_K is gear-independent and P_ICE(N) is monotone non-decreasing
in N (fuel-flow cap rises to 10500 rpm then flat), so F is maximised by the
largest N <= N_lim -- the same gear. The shift schedule IS the optimum.

N_lim is measured from telemetry (rpm just before each +1 upshift), not a reg
value (C9.8.2's 15000 rpm is a gearing-capability reference, not a limit). It is
an exposed knob (Rule 24). A single shift rpm for all gears is the standard QSS
simplification; per-gear shift points could refine it later.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class GearSchedule:
    gears: tuple          # gear numbers, ascending (1..G)
    k: tuple              # k_g [rpm per m/s] aligned to gears, strictly descending
    shift_rpm: float      # upshift rev limit N_lim
    upshift_v: tuple      # upshift speed out of each gear = shift_rpm / k_g [m/s], ascending


def _k_by_gear(gearfits_or_map):
    """Accept a list of GearFit (has .gear, .k) or a {gear: k} mapping."""
    if hasattr(gearfits_or_map, "items"):
        items = [(int(g), float(k)) for g, k in gearfits_or_map.items()]
    else:
        items = [(int(f.gear), float(f.k)) for f in gearfits_or_map]
    items.sort(key=lambda gk: gk[0])  # by gear number ascending
    return items


def build_schedule(gearfits_or_map, shift_rpm):
    """Build a GearSchedule from a GearFit list (or {gear: k}) and a shift rpm.

    Validates that k strictly decreases with gear number (so upshift speeds are
    strictly increasing); raises ValueError otherwise.
    """
    items = _k_by_gear(gearfits_or_map)
    if len(items) < 2:
        raise ValueError(f"need >= 2 gears, got {len(items)}")
    gears = tuple(g for g, _ in items)
    k = tuple(kk for _, kk in items)
    if any(k[i] <= k[i + 1] for i in range(len(k) - 1)):
        raise ValueError(f"k must strictly decrease with gear number, got {k}")
    if shift_rpm <= 0:
        raise ValueError(f"shift_rpm must be positive, got {shift_rpm}")
    upshift_v = tuple(shift_rpm / kk for kk in k)  # ascending (k descending)
    return GearSchedule(gears=gears, k=k, shift_rpm=float(shift_rpm),
                        upshift_v=upshift_v)


def select_gear(sched, v_ms):
    """Gear number at road speed v [m/s] (scalar or array).

    gear(v) = lowest gear with k_g*v <= shift_rpm, i.e. the first gear whose
    upshift speed is >= v; clamped to the top gear above its upshift speed.
    """
    vu = np.asarray(sched.upshift_v, float)        # ascending
    v = np.atleast_1d(np.asarray(v_ms, float))
    idx = np.searchsorted(vu, v, side="left")      # first gear with vu[idx] >= v
    idx = np.clip(idx, 0, len(sched.gears) - 1)     # clamp over-top to top gear
    gears = np.asarray(sched.gears)[idx]
    return gears[0] if np.asarray(v_ms).ndim == 0 else gears


def engine_speed_geared(sched, v_ms):
    """(gear, N) at road speed v [m/s] using the model. N = k[gear]*v [rpm].

    Consistent with powertrain.engine_speed(v, k_g) for the selected gear.
    Vectorises; returns (gear_array, N_array) for array input, (gear, N) scalars
    for scalar input.
    """
    vu = np.asarray(sched.upshift_v, float)
    k = np.asarray(sched.k, float)
    v = np.atleast_1d(np.asarray(v_ms, float))
    idx = np.clip(np.searchsorted(vu, v, side="left"), 0, len(sched.gears) - 1)
    gear = np.asarray(sched.gears)[idx]
    N = k[idx] * v
    if np.asarray(v_ms).ndim == 0:
        return int(gear[0]), float(N[0])
    return gear, N


def estimate_shift_rpm(rpm, n_gear, brake=None, min_gear=1, stat="median"):
    """Measured upshift rev limit from telemetry: rpm just before each +1 upshift.

    An upshift is a sample where n_gear increases by exactly 1 into a gear
    >= min_gear+1; the pre-shift rpm is the engine speed at the sample before the
    change. Braking samples (brake>0, if given) are excluded. Returns the median
    (default) or max of the pre-shift rpms; falls back to the max observed rpm if
    no clean upshift is found. Knobs exposed (Rule 24).
    """
    rpm = np.asarray(rpm, float)
    g = np.round(np.asarray(n_gear, float))
    valid = np.isfinite(g) & np.isfinite(rpm)
    dg = np.diff(g)
    # index i is the pre-shift sample if g[i]->g[i+1] is a +1 upshift
    up = (dg == 1.0) & valid[:-1] & valid[1:] & (g[:-1] >= min_gear)
    if brake is not None:
        b = np.asarray(brake, float)
        up &= (b[:-1] < 1.0)
    pre = rpm[:-1][up]
    pre = pre[np.isfinite(pre) & (pre > 0)]
    if pre.size == 0:
        finite = rpm[np.isfinite(rpm)]
        return float(np.max(finite)) if finite.size else float("nan")
    return float(np.median(pre)) if stat == "median" else float(np.max(pre))