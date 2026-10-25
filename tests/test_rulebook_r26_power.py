"""Per-article tests for R26 power-reduction limits (group 4): C5.12.4-7.

Two kinds of assertion:
  1. the encoded values match the regulation (C5.12.4,5,6,7), and
  2. the kinematic consequence da = dP/(m*v) brackets as predicted a-priori
     (Rule 13), using the 800 kg placeholder mass (real mass FITTED later).
"""
import math
import pytest
from stresstest.rulebook.loader import load_rulebook

M_PLACEHOLDER = 800.0   # kg, labelled placeholder (handover); NOT a fit
G = 9.81                # m/s^2
KPH = 1000.0 / 3600.0   # kph -> m/s


@pytest.fixture(scope="module")
def rb():
    return load_rulebook("r26")


# --- C5.12.4 step cut --------------------------------------------------

def test_c5124_values(rb):
    v = rb["C5.12.4"].value
    assert v["step_cut_max"] == 150.0
    assert v["step_hold_min"] == 1.0
    assert v["low_grip_sector_min_cut"] == 250.0

def test_c5124_mixed_unit_tag(rb):
    tv = rb["C5.12.4"]
    assert tv.unit == "mixed"
    assert tv.tag.value == "REG"
    assert tv.issue == "2026 C Iss21"

def test_c5124_step_decel_bracket(rb):
    # a = dP/(m*v); 150 kW step at 330 kph, 800 kg placeholder.
    dP = rb["C5.12.4"].value["step_cut_max"] * 1000.0  # kW -> W
    v = 330.0 * KPH
    a = dP / (M_PLACEHOLDER * v)
    assert 0.18 * G < a < 0.24 * G       # ~0.21 g
    assert math.isclose(a, 2.04, abs_tol=0.05)

def test_c5124_low_grip_exceeds_normal(rb):
    v = rb["C5.12.4"].value
    assert v["low_grip_sector_min_cut"] > v["step_cut_max"]


# --- C5.12.6 rate + total ----------------------------------------------

def test_c5126_values(rb):
    v = rb["C5.12.6"].value
    assert v["rate_max_long_sector"] == 50.0
    assert v["rate_max_default"] == 100.0
    assert v["long_sector_distance_threshold"] == 3500.0
    assert v["total_reduction_max"] == 700.0
    assert v["ersk_rate_gate"] == 100.0

def test_c5126_long_sector_rate_is_stricter(rb):
    v = rb["C5.12.6"].value
    assert v["rate_max_long_sector"] < v["rate_max_default"]

def test_c5126_ramp_decel_bracket(rb):
    # 50 kW/s ramp at 330 kph, 800 kg -> da/dt per second of ramp.
    dP = rb["C5.12.6"].value["rate_max_long_sector"] * 1000.0
    v = 330.0 * KPH
    da_dt = dP / (M_PLACEHOLDER * v)
    assert 0.05 * G < da_dt < 0.09 * G   # ~0.068 g per second
    assert math.isclose(da_dt, 0.68, abs_tol=0.05)

def test_c5126_total_mixed_unit(rb):
    assert rb["C5.12.6"].unit == "mixed"
    assert rb["C5.12.6"].tag.value == "REG"


# --- C5.12.5 condition-flag list ---------------------------------------

def test_c5125_increase_forbidden(rb):
    assert rb["C5.12.5"].value["increase_forbidden"] is True

def test_c5125_exceptions(rb):
    ex = rb["C5.12.5"].value["exceptions"]
    assert ex == ["boost_selected", "power_reduction_reset_permitted"]

def test_c5125_physics_branch_demo(rb):
    # the shape the physics layer consumes: membership test, not prose parse.
    ex = rb["C5.12.5"].value["exceptions"]
    assert "boost_selected" in ex
    assert "random_flag" not in ex


# --- C5.12.7 condition-flag list ---------------------------------------

def test_c5127_exception_count(rb):
    assert len(rb["C5.12.7"].value["exceptions"]) == 6

def test_c5127_key_thresholds_present(rb):
    ex = rb["C5.12.7"].value["exceptions"]
    for flag in ("theoretical_mguk_below_100kw", "speed_below_210kph",
                 "gearshift_in_progress", "driver_demand_negative",
                 "ice_power_negative", "needed_for_c5_2_8_cap"):
        assert flag in ex

def test_c5127_rate_cap_lifts_at_low_speed(rb):
    # the Rule 13 hypothesis in flag form: below 210 kph the rate cap lifts.
    assert "speed_below_210kph" in rb["C5.12.7"].value["exceptions"]


# --- cross-article: all REG, all tagged --------------------------------

def test_group4_all_reg(rb):
    for a in ("C5.12.4", "C5.12.5", "C5.12.6", "C5.12.7"):
        assert rb[a].tag.value == "REG"
        assert rb[a].issue == "2026 C Iss21"