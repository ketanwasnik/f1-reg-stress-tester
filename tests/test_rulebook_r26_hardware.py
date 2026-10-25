"""Per-article tests for R26 hardware group: C9.6.1, C9.8.2, C9.8.4, C10.7.2,
C11.6, B7.2.1c.

Value assertions plus the C9.8.4 shift-interruption distance bracket (Rule 13).
"""
import math
import pytest
from stresstest.rulebook.loader import load_rulebook

KPH = 1000.0 / 3600.0


@pytest.fixture(scope="module")
def rb():
    return load_rulebook("r26")


# --- C9.6.1 gears ------------------------------------------------------

def test_c961_values(rb):
    v = rb["C9.6.1"].value
    assert v["forward_gears"] == 8
    assert v["cvt_permitted"] is False


# --- C9.8.2 gear-speed requirement -------------------------------------

def test_c982_values(rb):
    v = rb["C9.8.2"].value
    assert v["min_speed_kmh"] == 80.0
    assert v["at_rpm"] == 15000.0
    assert rb["C9.8.2"].unit == "mixed"


# --- C9.8.4 shift durations --------------------------------------------

def test_c984_values(rb):
    v = rb["C9.8.4"].value
    assert v["upshift_max_ms"] == 200.0
    assert v["downshift_max_ms"] == 300.0
    assert v["upshift_disengage_max_ms"] == 80.0

def test_c984_downshift_slower_than_upshift(rb):
    v = rb["C9.8.4"].value
    assert v["downshift_max_ms"] > v["upshift_max_ms"]

def test_c984_shift_distance_bracket(rb):
    # d = v*t at 330 kph for up (200 ms) and down (300 ms).
    v = rb["C9.8.4"].value
    speed = 330.0 * KPH
    d_up = speed * v["upshift_max_ms"] / 1000.0
    d_down = speed * v["downshift_max_ms"] / 1000.0
    assert math.isclose(d_up, 18.33, abs_tol=0.1)
    assert math.isclose(d_down, 27.5, abs_tol=0.1)


# --- C10.7.2 dimensions ------------------------------------------------

def test_c1072_values(rb):
    v = rb["C10.7.2"].value
    assert v["rim_diameter_min"] == 462.5
    assert v["rim_diameter_max"] == 463.0
    assert v["lip_external_diameter"] == 496.0
    assert v["tyre_mounting_width_front"] == 315.0
    assert v["tyre_mounting_width_rear"] == 401.3
    assert rb["C10.7.2"].unit == "mm"

def test_c1072_rear_wider_than_front(rb):
    v = rb["C10.7.2"].value
    assert v["tyre_mounting_width_rear"] > v["tyre_mounting_width_front"]


# --- C11.6 brake ratio -------------------------------------------------

def test_c116_value(rb):
    assert rb["C11.6"].value == 1.2
    assert rb["C11.6"].unit == "dimensionless"


# --- B7.2.1c season caps -----------------------------------------------

def test_b721c_values(rb):
    v = rb["B7.2.1c"].value
    assert v["max_events_c5_2_10_ii"] == 12
    assert v["max_events_below_5mj"] == 4
    assert v["below_threshold_mj"] == 5.0

def test_b721c_sub_cap_within_total(rb):
    v = rb["B7.2.1c"].value
    assert v["max_events_below_5mj"] <= v["max_events_c5_2_10_ii"]

def test_b721c_is_section_b(rb):
    # sporting article -> Section B issue, not the C Iss21 of the rest.
    assert rb["B7.2.1c"].issue == "2026 B Iss09"


# --- deferred articles must be absent ----------------------------------

def test_fitted_later_not_encoded(rb):
    # gear ratios (C9.6.2) and tyre outer dia/grip (C10.8.2) are FITTED-later.
    assert rb.get("C9.6.2") is None
    assert rb.get("C10.8.2") is None


# --- cross-article: all REG --------------------------------------------

def test_group_hardware_all_reg(rb):
    for a in ("C9.6.1", "C9.8.2", "C9.8.4", "C10.7.2", "C11.6", "B7.2.1c"):
        assert rb[a].tag.value == "REG"