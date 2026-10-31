"""Analytic unit tests for the arc-length EOM kernel.

Expected values pre-registered (Rule 25), hand-derived from the closed forms
in eom.py. The work-energy identity test is the key physical check: the EOM is
d/ds(1/2 m_eff v^2) = F_x,net, so reconstructing the KE gradient from dv_ds must
return the net tangential force exactly.
"""

import numpy as np
import pytest

from stresstest.physics import eom
from stresstest.physics.grip import G_STD, normal_load

M = 800.0  # synthetic test mass [kg]


# --- effective_mass --------------------------------------------------------

def test_effective_mass_gamma_zero_is_m():
    assert eom.effective_mass(M, gamma=0.0) == M


def test_effective_mass_gamma_inflates():
    assert eom.effective_mass(M, gamma=0.1) == pytest.approx(1.1 * M)


# --- resistive_force -------------------------------------------------------

def test_resistive_drag_only():
    # theta = 0, q_l = 0, c_rr = 0  ->  F = q_d*v^2
    F = eom.resistive_force(M, 50.0, 0.0, q_d=0.9, q_l=0.0, c_rr=0.0)
    assert F == pytest.approx(0.9 * 2500.0)


def test_resistive_grade_only_sign():
    # v = 0, q_d = 0, c_rr = 0, sin(theta) = +/-0.05
    theta_up = np.arcsin(0.05)
    F_up = eom.resistive_force(M, 0.0, theta_up, q_d=0.0, q_l=0.0, c_rr=0.0)
    assert F_up == pytest.approx(M * G_STD * 0.05)
    # descent assists: resistance goes negative
    F_down = eom.resistive_force(M, 0.0, -theta_up, q_d=0.0, q_l=0.0, c_rr=0.0)
    assert F_down == pytest.approx(-M * G_STD * 0.05)


def test_resistive_rolling_only():
    # v = 0, theta = 0  ->  N = m*g ; rolling = c_rr*m*g
    F = eom.resistive_force(M, 0.0, 0.0, q_d=0.0, q_l=5.0, c_rr=0.012)
    assert F == pytest.approx(0.012 * M * G_STD)


def test_resistive_full_combination_matches_independent_sum():
    m, v, q_d, q_l, c_rr = M, 60.0, 0.9, 2.5, 0.012
    theta = np.arctan(0.03)
    N = normal_load(m, v, theta, q_l)
    expected = q_d * v**2 + c_rr * N + m * G_STD * np.sin(theta)
    F = eom.resistive_force(m, v, theta, q_d=q_d, q_l=q_l, c_rr=c_rr)
    assert F == pytest.approx(expected)


def test_resistive_vectorised():
    v = np.array([0.0, 50.0])
    F = eom.resistive_force(M, v, 0.0, q_d=0.9, q_l=0.0, c_rr=0.0)
    assert F[0] == pytest.approx(0.0)
    assert F[1] == pytest.approx(0.9 * 2500.0)


# --- dv_ds and the work-energy identity ------------------------------------

def test_dv_ds_steady_state_zero():
    # drive exactly balances resistance  ->  no speed change
    assert eom.dv_ds(50.0, 2000.0, 2000.0, m_eff=M) == 0.0


def test_dv_ds_value():
    # (5000 - 2000) / (800 * 50) = 3000 / 40000 = 0.075
    assert eom.dv_ds(50.0, 5000.0, 2000.0, m_eff=M) == pytest.approx(0.075)


def test_net_tangential_force():
    assert eom.net_tangential_force(5000.0, 2000.0) == pytest.approx(3000.0)


def test_work_energy_identity():
    # m_eff*v*dv/ds must reconstruct F_x,net exactly (the EOM is this identity).
    m_eff, v, f_tyre, f_resist = M, 73.0, 6200.0, 2450.0
    dvds = eom.dv_ds(v, f_tyre, f_resist, m_eff)
    ke_grad = eom.kinetic_energy_gradient(m_eff, v, dvds)
    assert ke_grad == pytest.approx(eom.net_tangential_force(f_tyre, f_resist))


def test_work_energy_identity_vectorised():
    m_eff = M
    v = np.array([30.0, 60.0, 90.0])
    f_tyre = np.array([8000.0, 5000.0, 1500.0])
    f_resist = np.array([1200.0, 3000.0, 6800.0])
    dvds = eom.dv_ds(v, f_tyre, f_resist, m_eff)
    ke_grad = eom.kinetic_energy_gradient(m_eff, v, dvds)
    np.testing.assert_allclose(ke_grad, f_tyre - f_resist)