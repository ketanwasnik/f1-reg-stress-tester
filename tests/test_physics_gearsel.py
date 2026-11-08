"""Unit tests for gear selection (speed -> gear -> engine speed).

Synthetic, pre-registered values (Rule 25). A clean 3-gear schedule with round
numbers makes the shift boundaries checkable by hand; the realistic 8-gear
Suzuka k-set (from the committed fit) checks the top-gear a-priori.
"""

import numpy as np
import pytest

from stresstest.physics import gearsel

# Clean 3-gear schedule: k = 300, 200, 100 rpm/(m/s); shift at 12000 rpm.
# upshift speeds: 40, 60, 120 m/s.
K_SIMPLE = {1: 300.0, 2: 200.0, 3: 100.0}
SHIFT = 12000.0

# Realistic Suzuka 8-gear k-set: k_g = 30*G_g/(pi*0.36), G from the committed fit.
G_SUZUKA = [15.21, 11.80, 9.51, 8.01, 6.85, 6.02, 5.23, 4.67]
K_SUZUKA = {i + 1: 30.0 * G / (np.pi * 0.36) for i, G in enumerate(G_SUZUKA)}


# --- build_schedule --------------------------------------------------------

def test_build_from_map_and_upshift_speeds():
    s = gearsel.build_schedule(K_SIMPLE, SHIFT)
    assert s.gears == (1, 2, 3)
    np.testing.assert_allclose(s.upshift_v, [40.0, 60.0, 120.0])


def test_build_from_gearfit_list():
    class GF:  # minimal stand-in for GearFit (only .gear, .k are read)
        def __init__(self, gear, k):
            self.gear, self.k = gear, k
    fits = [GF(2, 200.0), GF(1, 300.0), GF(3, 100.0)]  # unordered
    s = gearsel.build_schedule(fits, SHIFT)
    assert s.gears == (1, 2, 3)
    assert s.k == (300.0, 200.0, 100.0)


def test_build_rejects_non_decreasing_k():
    with pytest.raises(ValueError):
        gearsel.build_schedule({1: 200.0, 2: 300.0}, SHIFT)  # k increases -> bad


# --- select_gear boundaries ------------------------------------------------

def test_gear_at_low_speed_is_first():
    s = gearsel.build_schedule(K_SIMPLE, SHIFT)
    assert gearsel.select_gear(s, 10.0) == 1


def test_gear_switches_at_upshift_speed():
    s = gearsel.build_schedule(K_SIMPLE, SHIFT)
    # at exactly 40 m/s, k_1*v = 12000 = shift -> still gear 1 (<=); just above -> 2
    assert gearsel.select_gear(s, 40.0) == 1
    assert gearsel.select_gear(s, 40.001) == 2
    assert gearsel.select_gear(s, 60.0) == 2
    assert gearsel.select_gear(s, 60.001) == 3


def test_gear_clamps_to_top_above_limit():
    s = gearsel.build_schedule(K_SIMPLE, SHIFT)
    assert gearsel.select_gear(s, 200.0) == 3  # above top upshift speed -> clamp


def test_gear_monotonic_nondecreasing_in_v():
    s = gearsel.build_schedule(K_SUZUKA, 11800.0)
    v = np.linspace(5, 95, 400)
    g = gearsel.select_gear(s, v)
    assert np.all(np.diff(g) >= 0)


def test_select_gear_vectorised_matches_scalar():
    s = gearsel.build_schedule(K_SIMPLE, SHIFT)
    v = np.array([10.0, 50.0, 70.0, 130.0])
    vec = gearsel.select_gear(s, v)
    scal = [gearsel.select_gear(s, float(x)) for x in v]
    np.testing.assert_array_equal(vec, scal)


# --- engine_speed_geared ---------------------------------------------------

def test_engine_speed_matches_k_times_v():
    s = gearsel.build_schedule(K_SIMPLE, SHIFT)
    g, N = gearsel.engine_speed_geared(s, 50.0)  # gear 2, N = 200*50 = 10000
    assert g == 2
    assert N == pytest.approx(10000.0)


def test_engine_speed_never_exceeds_shift_in_valid_range():
    s = gearsel.build_schedule(K_SUZUKA, 11800.0)
    v = np.linspace(5, 91, 500)                 # up to just below top speed
    _, N = gearsel.engine_speed_geared(s, v)
    assert np.all(N <= 11800.0 + 1e-6)


def test_top_gear_aprioiri_suzuka():
    # top gear at 329 km/h = 91.4 m/s should be ~11300 rpm (handover a-priori)
    s = gearsel.build_schedule(K_SUZUKA, 12000.0)
    g, N = gearsel.engine_speed_geared(s, 91.4)
    assert g == 8
    assert N == pytest.approx(11325.0, abs=60.0)


# --- estimate_shift_rpm ----------------------------------------------------

def test_estimate_shift_rpm_recovers_preshift():
    # gears step 1->2->3; rpm peaks at 11900, 11850 just before each upshift
    n_gear = np.array([1, 1, 1, 2, 2, 2, 3, 3])
    rpm = np.array([9000, 10500, 11900, 8000, 10000, 11850, 8200, 9000.0])
    est = gearsel.estimate_shift_rpm(rpm, n_gear)
    assert est == pytest.approx(np.median([11900.0, 11850.0]))


def test_estimate_shift_rpm_excludes_braking_upshift():
    n_gear = np.array([1, 1, 2, 2, 3])
    rpm = np.array([9000, 11900, 8000, 11850, 9000.0])
    brake = np.array([0, 100, 0, 0, 0.0])          # the 1->2 upshift is under braking
    est = gearsel.estimate_shift_rpm(rpm, n_gear, brake=brake)
    assert est == pytest.approx(11850.0)           # only the clean 2->3 upshift


def test_estimate_shift_rpm_fallback_to_max():
    n_gear = np.array([3, 3, 3, 3])                # no upshift at all
    rpm = np.array([9000, 11000, 11700, 10000.0])
    est = gearsel.estimate_shift_rpm(rpm, n_gear)
    assert est == pytest.approx(11700.0)