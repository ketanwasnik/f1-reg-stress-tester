"""Analytic unit tests for the grip kernel (point-mass friction circle).

Expected values pre-registered (Rule 25): each is hand-derived from the closed
forms in grip.py, not back-fitted to the code. m, v, kappa etc. are synthetic
clean numbers chosen so the arithmetic is checkable by hand.
"""

import numpy as np
import pytest

from stresstest.physics import grip
from stresstest.physics.grip import G_STD

M = 800.0  # synthetic test mass [kg] (not a vehicle value; clean arithmetic)


# --- normal_load -----------------------------------------------------------

def test_normal_load_static_flat():
    # v = 0, theta = 0  ->  N = m*g
    assert grip.normal_load(M, 0.0, 0.0, q_l=2.5) == pytest.approx(M * G_STD)


def test_normal_load_downforce_adds_as_v2():
    # theta = 0, v = 50, q_l = 2.5  ->  N = m*g + q_l*v^2 = 7848 + 6250
    N = grip.normal_load(M, 50.0, 0.0, q_l=2.5)
    assert N == pytest.approx(M * G_STD + 2.5 * 2500.0)


def test_normal_load_grade_scales_weight_by_cos():
    # theta = 60 deg, v = 0  ->  N = m*g*cos(60) = m*g*0.5
    N = grip.normal_load(M, 0.0, np.pi / 3, q_l=2.5)
    assert N == pytest.approx(M * G_STD * 0.5)


# --- apex_speed ------------------------------------------------------------

def test_apex_speed_skidpad_no_downforce():
    # q_l = 0, theta = 0, R = 20 (kappa = 0.05)  ->  v = sqrt(mu*g*R)
    v = grip.apex_speed(M, 1.0 / 20.0, 0.0, mu=1.5, q_l=0.0)
    assert v == pytest.approx(np.sqrt(1.5 * G_STD * 20.0))


def test_apex_speed_with_downforce_finite():
    # kappa = 0.02, mu = 1.5, q_l = 2.0:
    # denom = 800*0.02 - 1.5*2.0 = 13 ; num = 1.5*800*9.81 = 11772
    v = grip.apex_speed(M, 0.02, 0.0, mu=1.5, q_l=2.0)
    assert v == pytest.approx(np.sqrt(11772.0 / 13.0))


def test_apex_speed_downforce_limited_is_inf():
    # denom = 800*0.001 - 1.5*2.0 = -2.2 < 0  ->  unbounded
    v = grip.apex_speed(M, 0.001, 0.0, mu=1.5, q_l=2.0)
    assert np.isinf(v)


def test_apex_speed_straight_is_inf():
    v = grip.apex_speed(M, 0.0, 0.0, mu=1.5, q_l=2.0)
    assert np.isinf(v)


def test_apex_speed_vectorised():
    kappa = np.array([0.0, 0.02, 0.001])
    v = grip.apex_speed(M, kappa, 0.0, mu=1.5, q_l=2.0)
    assert np.isinf(v[0])
    assert v[1] == pytest.approx(np.sqrt(11772.0 / 13.0))
    assert np.isinf(v[2])


# --- is_downforce_limited --------------------------------------------------

def test_downforce_limited_boolean():
    assert grip.is_downforce_limited(M, 0.02, mu=1.5, q_l=2.0) is np.False_ or \
        not grip.is_downforce_limited(M, 0.02, mu=1.5, q_l=2.0)
    assert grip.is_downforce_limited(M, 0.001, mu=1.5, q_l=2.0)


# --- lateral_force / max_long_force / feasibility --------------------------

def test_max_long_force_on_straight_equals_mu_N():
    # kappa = 0  ->  no lateral demand  ->  F_x,max = mu*N
    N = grip.normal_load(M, 50.0, 0.0, q_l=2.0)
    Fx = grip.max_long_force(M, 50.0, 0.0, 0.0, mu=1.5, q_l=2.0)
    assert Fx == pytest.approx(1.5 * N)


def test_max_long_force_zero_at_apex():
    # at the apex speed the whole circle is used laterally  ->  F_x,max = 0
    v_apex = grip.apex_speed(M, 0.02, 0.0, mu=1.5, q_l=2.0)
    Fx = grip.max_long_force(M, v_apex, 0.02, 0.0, mu=1.5, q_l=2.0)
    assert Fx == pytest.approx(0.0, abs=1e-6)


def test_max_long_force_infeasible_returns_zero():
    # v above the apex for this corner  ->  lateral demand exceeds grip
    Fx = grip.max_long_force(M, 40.0, 0.02, 0.0, mu=1.5, q_l=2.0)
    assert Fx == 0.0
    assert not grip.grip_feasible(M, 40.0, 0.02, 0.0, mu=1.5, q_l=2.0)


def test_grip_feasible_true_below_apex():
    v_apex = grip.apex_speed(M, 0.02, 0.0, mu=1.5, q_l=2.0)
    assert grip.grip_feasible(M, 0.9 * v_apex, 0.02, 0.0, mu=1.5, q_l=2.0)


def test_lateral_force_matches_mu_N_at_apex():
    # consistency: F_y(v_apex) == mu*N(v_apex)
    v_apex = grip.apex_speed(M, 0.02, 0.0, mu=1.5, q_l=2.0)
    F_y = grip.lateral_force(M, v_apex, 0.02)
    N = grip.normal_load(M, v_apex, 0.0, q_l=2.0)
    assert F_y == pytest.approx(1.5 * N)