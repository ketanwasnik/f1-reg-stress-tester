"""Unit tests for car_data -> arc-length alignment.

Synthetic LapTrace / CarData with known geometry and timing so the mapping is
checkable by hand: a straight 30 m run sampled at 1 Hz, with car_data offset
half a second, must map to the midpoints at 5, 15, 25 m.
"""

import numpy as np
import pytest

from stresstest.world.align import align_car_data, speed_at_s
from stresstest.world.openf1 import CarData, LapTrace


def _trace(t_abs, x, y, z=None):
    x = np.asarray(x, float)
    return LapTrace(
        x=x, y=np.asarray(y, float),
        z=np.zeros_like(x) if z is None else np.asarray(z, float),
        t_abs=np.asarray(t_abs, float), year=2026, circuit="TEST",
        session="Qualifying", driver_number=1, lap_number=1,
        lap_duration=float(t_abs[-1] - t_abs[0]), session_key=0, n_raw=len(x),
    )


def _car(t_abs, speed_kmh, throttle=None, brake=None):
    t_abs = np.asarray(t_abs, float)
    z = np.zeros_like(t_abs)
    return CarData(
        speed=np.asarray(speed_kmh, float), rpm=z.copy(), n_gear=z.copy(),
        throttle=z.copy() if throttle is None else np.asarray(throttle, float),
        brake=z.copy() if brake is None else np.asarray(brake, float),
        drs=z.copy(), t_abs=t_abs, driver_number=1, session_key=0,
    )


def test_maps_car_samples_to_midpoints():
    # location: x = 0,10,20,30 at t = 100,101,102,103  ->  s_raw = 0,10,20,30
    trace = _trace([100, 101, 102, 103], [0, 10, 20, 30], [0, 0, 0, 0])
    # car samples at t = 100.5,101.5,102.5  ->  s = 5,15,25
    car = _car([100.5, 101.5, 102.5], [36.0, 72.0, 108.0])  # km/h -> 10,20,30 m/s
    a = align_car_data(trace, car)
    np.testing.assert_allclose(a.s, [5.0, 15.0, 25.0])
    np.testing.assert_allclose(a.speed, [10.0, 20.0, 30.0])
    assert a.n == 3


def test_excludes_samples_outside_window():
    trace = _trace([100, 101, 102, 103], [0, 10, 20, 30], [0, 0, 0, 0])
    # two samples outside [100,103] must be dropped
    car = _car([99.0, 101.5, 104.0], [36.0, 72.0, 36.0])
    a = align_car_data(trace, car)
    assert a.n == 1
    np.testing.assert_allclose(a.s, [15.0])


def test_speed_unit_conversion_kmh_to_ms():
    trace = _trace([0, 1], [0, 100], [0, 0])
    car = _car([0.5], [180.0])  # 180 km/h -> 50 m/s
    a = align_car_data(trace, car)
    assert a.speed[0] == pytest.approx(50.0)


def test_speed_at_s_interpolates():
    trace = _trace([100, 101, 102, 103], [0, 10, 20, 30], [0, 0, 0, 0])
    car = _car([100.5, 101.5, 102.5], [36.0, 72.0, 108.0])
    a = align_car_data(trace, car)
    # halfway between s=5 (10 m/s) and s=15 (20 m/s) -> 15 m/s at s=10
    assert speed_at_s(a, 10.0) == pytest.approx(15.0)


def test_throttle_brake_carried_through():
    trace = _trace([100, 101, 102], [0, 10, 20], [0, 0, 0])
    car = _car([100.5, 101.5], [36.0, 72.0], throttle=[100.0, 0.0],
               brake=[0.0, 100.0])
    a = align_car_data(trace, car)
    np.testing.assert_allclose(a.throttle, [100.0, 0.0])
    np.testing.assert_allclose(a.brake, [0.0, 100.0])


def test_handles_unsorted_and_nan_timestamps():
    # one NaN location timestamp is dropped; remaining still align
    trace = _trace([100, np.nan, 102, 103], [0, 10, 20, 30], [0, 0, 0, 0])
    car = _car([101.0, 102.5], [72.0, 108.0])
    a = align_car_data(trace, car)
    assert a.n == 2
    assert np.all(np.diff(a.s) > 0)  # sorted by s


def test_too_few_points_raises():
    trace = _trace([100], [0], [0])
    car = _car([100.0], [36.0])
    with pytest.raises(ValueError):
        align_car_data(trace, car)

def test_aligned_samples_keep_their_timestamps():
    trace = _trace([100, 101, 102, 103], [0, 10, 20, 30], [0, 0, 0, 0])
    al = align_car_data(trace, _car([102.5, 100.5, 101.5, 99.0], [250, 200, 220, 1]))
    np.testing.assert_allclose(al.t_abs, [100.5, 101.5, 102.5])   # 99.0 outside
    np.testing.assert_allclose(al.s, [5, 15, 25])                  # same order as s