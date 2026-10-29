"""Gear-ratio estimation from telemetry (FITTED deferral C9.6.2).

N = k_g * v per gear (k_g = 30*G_g / (pi*r)) holds only under NO SLIP: OpenF1
`speed` is ground speed, so braking lock-up (N below the line) and corner-exit
wheelspin (N above it) scatter the points. We therefore (a) keep only steady,
non-braking, non-shifting samples and (b) estimate k_g as the median of N/v,
which locks onto the no-slip cluster and ignores the slip tails. A per-gear
clean_frac (share of in-gear samples within +/-2% of k_g) reports how
well-determined each gear is honestly, in place of a misleadingly tight CI.

k_g = G_g/r is what the QSS force balance needs (identifiable, no degeneracy).
The absolute ratio G_g = k_g * pi * r / 30 is DERIVED by anchoring r with the
published tyre OD (720 mm -> r = 0.36 m; Pirelli/FIA 18-inch, PUBLIC); only G_g
inherits the static-vs-rolling-radius systematic (~3-5%), not k_g.
Ref: Gillespie, Fundamentals of Vehicle Dynamics (1992), Ch. 2.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

TYRE_OD_M = 0.720          # PUBLIC: Pirelli 18-inch F1 tyre overall diameter
ROLLING_RADIUS_M = TYRE_OD_M / 2.0   # static; rolling radius deflects a few %


@dataclass(frozen=True)
class GearFit:
    gear: int
    k: float          # median slope, rpm per (m/s)  (= G_g/r up to 30/pi)
    k_lo: float       # 95% bootstrap CI on the median
    k_hi: float
    ratio: float      # absolute total ratio G_g = k * pi * r / 30
    ratio_lo: float
    ratio_hi: float
    clean_frac: float  # share of in-gear samples within +/-clean_band of k
    n: int             # in-gear samples above min speed
    n_used: int        # after steady + non-braking filter
    v_min_kmh: float
    v_max_kmh: float


def fit_gear_ratios(speed_kmh, rpm, n_gear, brake=None, r_rolling=ROLLING_RADIUS_M,
                    min_speed_kmh=60.0, min_points=20, clean_band=0.02,
                    n_boot=400, seed=0):
    """Estimate k_g (and G_g) per gear by the median of N/v over no-slip samples.

    Drops shift transients (gear != both neighbours) and, if `brake` is given,
    braking samples (lock-up). Returns a list[GearFit] ordered by gear.
    """
    speed_kmh = np.asarray(speed_kmh, float)
    rpm = np.asarray(rpm, float)
    g = np.asarray(n_gear, float)
    rng = np.random.default_rng(seed)
    factor = np.pi * r_rolling / 30.0

    steady = np.ones(len(g), bool)
    steady[1:-1] = (g[1:-1] == g[:-2]) & (g[1:-1] == g[2:])   # gear held across neighbours
    nobrake = np.ones(len(g), bool) if brake is None else (np.asarray(brake, float) < 1.0)

    out = []
    for gg in sorted({int(x) for x in g[np.isfinite(g)].tolist() if x >= 1}):
        base = (g == gg) & (speed_kmh > min_speed_kmh) & (rpm > 0) & np.isfinite(rpm)
        n_base = int(base.sum())
        m = base & steady & nobrake
        if m.sum() < min_points:
            continue
        v = speed_kmh[m] / 3.6
        N = rpm[m]
        rho = N / v
        k = float(np.median(rho))
        clean = float(np.mean(np.abs(rho - k) <= clean_band * k))
        boot = np.array([np.median(rng.choice(rho, len(rho), replace=True))
                         for _ in range(n_boot)])
        k_lo, k_hi = (float(x) for x in np.percentile(boot, [2.5, 97.5]))
        out.append(GearFit(
            gear=gg, k=k, k_lo=k_lo, k_hi=k_hi,
            ratio=k * factor, ratio_lo=k_lo * factor, ratio_hi=k_hi * factor,
            clean_frac=clean, n=n_base, n_used=int(m.sum()),
            v_min_kmh=float(speed_kmh[base].min()), v_max_kmh=float(speed_kmh[base].max()),
        ))
    return out