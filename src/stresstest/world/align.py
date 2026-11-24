"""Align car_data onto the lap's arc-length axis.

car_data (speed, throttle, brake) and the location trace (x, y, z -> s) are
two separate OpenF1 streams with no shared position key; the only key common
to both is the timestamp. This module maps each car_data sample onto the lap's
arc length s by:

  1. s_raw(t) : cumulative chord length of the raw location points vs their
                timestamps (t_abs), i.e. the car's track position over time.
  2. s_car    : interpolate each car_data timestamp through s_raw(t), keeping
                only samples inside the lap's time window.

The result is speed / throttle / brake as functions of s, ready to sample at
corner apexes (aero fit) or filter for coasting (coast-down), and to compare a
modelled v(s) against the measured trace at Gate 1.

Note: s here is the RAW chord length (~5807 m at Suzuka), while the geometry
kernel reports s on the smoothed/resampled curve (~5759 m, 0.8% shorter).
Sampling kappa and v at the same apex s is consistent within fit noise; the
0.8% offset is a disclosed limit, not corrected in v1.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .geometry import arc_length
from .openf1 import CarData, LapTrace


@dataclass(frozen=True)
class AlignedLap:
    s: np.ndarray          # arc length of each car_data sample in the lap, m (sorted)
    speed: np.ndarray      # m/s (converted from km/h)
    throttle: np.ndarray   # as reported (0-100)
    brake: np.ndarray      # as reported (0-100, or 0/1)
    n: int                 # samples retained inside the lap window
    t_abs: np.ndarray | None = None   # POSIX epoch of each sample (same order as s)


def align_car_data(trace: LapTrace, car: CarData) -> AlignedLap:
    """Map car_data onto arc length using the shared timestamp axis.

    Returns an AlignedLap with speed in m/s, sorted by s, covering only the
    car_data samples whose timestamp falls inside the location trace's window.
    Raises ValueError if the trace has fewer than two valid timed points.
    """
    t_loc = np.asarray(trace.t_abs, float)
    good_loc = np.isfinite(t_loc)
    if good_loc.sum() < 2:
        raise ValueError("LapTrace has fewer than two timed points for alignment")

    x = np.asarray(trace.x, float)[good_loc]
    y = np.asarray(trace.y, float)[good_loc]
    t_loc = t_loc[good_loc]
    order = np.argsort(t_loc)              # ensure monotone time for interp
    t_loc, x, y = t_loc[order], x[order], y[order]
    s_raw = arc_length(x, y)

    t_car = np.asarray(car.t_abs, float)
    in_win = np.isfinite(t_car) & (t_car >= t_loc[0]) & (t_car <= t_loc[-1])
    t_car = t_car[in_win]
    s_car = np.interp(t_car, t_loc, s_raw)

    speed_ms = np.asarray(car.speed, float)[in_win] / 3.6
    throttle = np.asarray(car.throttle, float)[in_win]
    brake = np.asarray(car.brake, float)[in_win]
    t_kept = t_car

    order_s = np.argsort(s_car)            # sort by s for downstream interpolation
    return AlignedLap(
        s=s_car[order_s], speed=speed_ms[order_s],
        throttle=throttle[order_s], brake=brake[order_s], n=int(in_win.sum()),
        t_abs=t_kept[order_s],
    )


def speed_at_s(aligned: AlignedLap, s_query):
    """Interpolate aligned speed (m/s) at arc-length position(s) s_query."""
    return np.interp(np.asarray(s_query, float), aligned.s, aligned.speed)