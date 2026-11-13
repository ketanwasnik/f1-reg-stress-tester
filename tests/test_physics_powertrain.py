"""Tests for the powertrain force model, verified against the real R26/R27 REG
values (used as fixtures -- the module itself hardcodes none).

Fixtures mirror the rulebook YAML: C5.2.4 fuel line, C5.2.3 ceiling, C5.2.7 cap,
and C5.2.8 deploy curves for r26 (OT-active taper), r27 (flat), r27_a5 (shaped).
Expected numbers pre-registered (Rule 25) from the §4a/§4b derivation.
"""

import numpy as np
import pytest

from stresstest.physics import powertrain as pt

# --- REG fixtures (from the rulebook) --------------------------------------
FUEL_R26 = {"segments": [{"in_min": 0.0, "in_max": 10500.0, "slope": 0.27, "intercept": 165.0}]}
FUEL_R27 = {"segments": [{"in_min": 0.0, "in_max": 10500.0, "slope": 0.284, "intercept": 168.0}]}
CEIL_R26, CEIL_R27 = 3000.0, 3150.0
CAP_R26, CAP_R27 = 350.0, 375.0

OT_ACTIVE_R26 = {"segments": [
    {"in_min": None, "in_max": 355.0, "slope": -20.0, "intercept": 7100.0},
    {"in_min": 355.0, "in_max": None, "slope": 0.0, "intercept": 0.0}]}
OT_ACTIVE_R27 = {"segments": [{"in_min": None, "in_max": None, "slope": 0.0, "intercept": 350.0}]}
OT_ACTIVE_R27_A5 = {"segments": [
    {"in_min": None, "in_max": 337.5, "slope": 0.0, "intercept": 350.0},
    {"in_min": 337.5, "in_max": 355.0, "slope": -20.0, "intercept": 7100.0},
    {"in_min": 355.0, "in_max": None, "slope": 0.0, "intercept": 0.0}]}


# --- eval_piecewise + fuel flow --------------------------------------------

def test_eval_piecewise_basic_and_scalar():
    assert pt.eval_piecewise(FUEL_R26, 10000.0) == pytest.approx(0.27 * 10000 + 165)
    arr = pt.eval_piecewise(FUEL_R26, np.array([0.0, 5000.0]))
    np.testing.assert_allclose(arr, [165.0, 0.27 * 5000 + 165])


def test_fuel_flow_continuity_at_10500_r26():
    # line reaches the ceiling exactly at 10500 rpm; above it the ceiling binds
    assert pt.fuel_energy_flow_max(10500.0, FUEL_R26, CEIL_R26) == pytest.approx(3000.0)
    assert pt.fuel_energy_flow_max(12000.0, FUEL_R26, CEIL_R26) == pytest.approx(3000.0)
    assert pt.fuel_energy_flow_max(10499.0, FUEL_R26, CEIL_R26) == pytest.approx(0.27 * 10499 + 165)


def test_fuel_flow_continuity_at_10500_r27():
    assert pt.fuel_energy_flow_max(10500.0, FUEL_R27, CEIL_R27) == pytest.approx(3150.0)
    assert pt.fuel_energy_flow_max(13000.0, FUEL_R27, CEIL_R27) == pytest.approx(3150.0)


def test_ice_peak_power_r26():
    # N >= 10500, eta_th 0.45: P_ICE = 0.45 * 3000e6/3600 = 375 kW
    p = pt.ice_power(11000.0, FUEL_R26, CEIL_R26, eta_th=0.45)
    assert p == pytest.approx(375_000.0, rel=1e-6)


def test_ice_peak_power_r27_higher():
    p = pt.ice_power(11000.0, FUEL_R27, CEIL_R27, eta_th=0.45)
    assert p == pytest.approx(0.45 * 3150e6 / 3600, rel=1e-6)   # ~393.75 kW
    assert p > pt.ice_power(11000.0, FUEL_R26, CEIL_R26, eta_th=0.45)


def test_ice_power_scales_with_eta_th():
    lo = pt.ice_power(11000.0, FUEL_R26, CEIL_R26, eta_th=0.42)
    hi = pt.ice_power(11000.0, FUEL_R26, CEIL_R26, eta_th=0.48)
    assert hi / lo == pytest.approx(0.48 / 0.42, rel=1e-9)


# --- MGU-K deploy ----------------------------------------------------------

def test_deploy_r26_ot_active_clip_and_taper():
    # below 337.5 kph: abs cap 350; at 345: 7100-6900=200; at/above 355: 0
    assert pt.mguk_deploy_dc(300.0, OT_ACTIVE_R26, CAP_R26) == pytest.approx(350.0)
    assert pt.mguk_deploy_dc(337.5, OT_ACTIVE_R26, CAP_R26) == pytest.approx(350.0)
    assert pt.mguk_deploy_dc(345.0, OT_ACTIVE_R26, CAP_R26) == pytest.approx(200.0)
    assert pt.mguk_deploy_dc(355.0, OT_ACTIVE_R26, CAP_R26) == pytest.approx(0.0)
    assert pt.mguk_deploy_dc(360.0, OT_ACTIVE_R26, CAP_R26) == pytest.approx(0.0)


def test_deploy_r27_flat_held_at_all_speeds():
    for v in (100.0, 300.0, 350.0, 400.0):
        assert pt.mguk_deploy_dc(v, OT_ACTIVE_R27, CAP_R27) == pytest.approx(350.0)


def test_deploy_r27_a5_tapers_where_r27_holds_flat():
    # the A5 robustness flip: at 350 kph A5 cuts to 100 kW vs R27's flat 350
    assert pt.mguk_deploy_dc(300.0, OT_ACTIVE_R27_A5, CAP_R27) == pytest.approx(350.0)
    assert pt.mguk_deploy_dc(350.0, OT_ACTIVE_R27_A5, CAP_R27) == pytest.approx(100.0)
    assert pt.mguk_deploy_dc(350.0, OT_ACTIVE_R27, CAP_R27) == pytest.approx(350.0)


def test_deploy_vectorised():
    v = np.array([300.0, 345.0, 360.0])
    out = pt.mguk_deploy_dc(v, OT_ACTIVE_R26, CAP_R26)
    np.testing.assert_allclose(out, [350.0, 200.0, 0.0])


# --- combined force + engine speed -----------------------------------------

def test_drive_force_peak_power_balance():
    # R26 top: P_ICE 375 kW, P_K 350 kW DC -> P_wheel = 0.95*(375e3+0.97*350e3)
    p_ice = 375_000.0
    v = 91.4  # ~329 km/h
    F = pt.drive_force(v, p_ice, 350.0, eta_dt=0.95, eff_corr=0.97)
    p_wheel_expected = 0.95 * (375_000.0 + 0.97 * 350_000.0)
    assert F * v == pytest.approx(p_wheel_expected, rel=1e-9)
    # implied drag group q_d = P_wheel / v^3 should land near the 0.89 a-priori
    assert p_wheel_expected / v**3 == pytest.approx(0.89, abs=0.03)


def test_drive_force_harvest_uses_inverse():
    # C5.2.21 "or its inverse": harvest is mechanical -> DC, so 150 kW at the DC bus
    # costs 150/0.97 kW at the crank (not 0.97*150)
    v, p_ice = 60.0, 300_000.0
    F = pt.drive_force(v, p_ice, -150.0, eta_dt=0.95, eff_corr=0.97)
    assert F * v == pytest.approx(0.95 * (p_ice - 150_000.0 / 0.97), rel=1e-12)


def test_drive_force_deploy_bit_identical_and_vectorised():
    # deploy side unchanged bit for bit; mixed-sign arrays take the right branch each
    v = np.array([30.0, 60.0, 80.0])
    pk = np.array([350.0, 0.0, -200.0])
    F = pt.drive_force(v, 3e5, pk, eta_dt=0.95, eff_corr=0.97)
    assert F[0] == 0.95 * (3e5 + 0.97 * 350.0 * 1.0e3) / 30.0
    assert F[1] == 0.95 * 3e5 / 60.0
    assert F[2] * 80.0 == pytest.approx(0.95 * (3e5 - 200e3 / 0.97), rel=1e-12)


def test_engine_speed_from_kg():
    # N = k_g * v; a representative k_g ~ 123 rpm per (m/s) at 91 m/s ~ 11200 rpm
    assert pt.engine_speed(91.4, 123.0) == pytest.approx(123.0 * 91.4)