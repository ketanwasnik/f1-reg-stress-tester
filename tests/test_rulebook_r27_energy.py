"""R27 delta overlay, group (i): clean energy/fuel deltas + C5.12.9.

Tests two things the overlay architecture must guarantee:
  1. the changed articles carry the new R27 values with r27 provenance;
  2. the UNCHANGED articles are inherited from r26 (not duplicated), which is
     what makes r27.yaml a true 2026->2027 diff (D-D).
Plus the a-priori fuel-curve continuity check (Rule 13).
"""
import math
import pytest
from stresstest.rulebook.loader import load_rulebook


@pytest.fixture(scope="module")
def r26():
    return load_rulebook("r26")


@pytest.fixture(scope="module")
def r27():
    return load_rulebook("r27")


# --- changed values ----------------------------------------------------

def test_fuel_cap_raised(r27):
    assert r27["C5.2.3"].value["fuel_energy_flow_max"] == 3150.0
    assert r27["C5.2.3"].value["per_cylinder_max"] == 550.0   # unchanged sub-limit

def test_fuel_curve_coefficients(r27):
    seg = r27["C5.2.4"].value["segments"][0]
    assert seg["slope"] == 0.284
    assert seg["intercept"] == 168.0

def test_ersk_power_raised(r27):
    assert r27["C5.2.7"].value == 375.0

def test_soc_window_raised(r27):
    assert r27["C5.2.9"].value == 4.5

def test_recharge_adds_special_laps(r27):
    v = r27["C5.2.10"].value
    assert v["special_laps_b"] == 10.0
    # base and i-iii unchanged from R26
    assert v["base"] == 8.5
    assert v["quali_floor_ii"] == 4.0

def test_total_reduction_cap_raised(r27):
    assert r27["C5.12.6"].value["total_reduction_max"] == 725.0
    # rates unchanged
    assert r27["C5.12.6"].value["rate_max_long_sector"] == 50.0

def test_c5129_is_r27_only(r26, r27):
    assert r26.get("C5.12.9") is None       # absent in R26
    assert r27["C5.12.9"].value["mguk_dc_floor"] == 350.0
    assert r27["C5.12.9"].value["min_demand_rpm_threshold"] == 10000.0


# --- overlay provenance ------------------------------------------------

def test_changed_articles_from_r27(r27):
    for a in ("C5.2.3", "C5.2.4", "C5.2.7", "C5.2.9", "C5.2.10",
              "C5.12.6", "C5.12.9"):
        assert r27.provenance[a] == "r27"

def test_unchanged_articles_inherited(r27):
    # these are NOT in r27.yaml -> must come from the r26 base
    # (C5.2.8 is overlaid by R27 group iii, so it is NOT in this list)
    for a in ("C5.2.5", "C5.12.4", "C5.12.7", "C4.1", "C9.8.4"):
        assert r27.provenance[a] == "r26"

def test_r27_adds_exactly_one_article(r26, r27):
    assert len(r27.articles()) == len(r26.articles()) + 1   # only C5.12.9 is new


# --- directional + continuity checks (a-priori, Rule 13) ---------------

def test_deltas_direction(r26, r27):
    assert r27["C5.2.7"].value > r26["C5.2.7"].value
    assert r27["C5.2.9"].value > r26["C5.2.9"].value
    assert (r27["C5.2.3"].value["fuel_energy_flow_max"]
            > r26["C5.2.3"].value["fuel_energy_flow_max"])
    assert (r27["C5.12.6"].value["total_reduction_max"]
            > r26["C5.12.6"].value["total_reduction_max"])

def test_r27_fuel_curve_continuous_at_breakpoint(r27):
    # R27 ramp must meet the R27 flat cap at 10500 rpm.
    seg = r27["C5.2.4"].value["segments"][0]
    ef_10500 = seg["slope"] * 10500 + seg["intercept"]
    assert math.isclose(ef_10500, 3150.0, abs_tol=1e-6)
    assert math.isclose(ef_10500,
                        r27["C5.2.3"].value["fuel_energy_flow_max"], abs_tol=1e-6)

def test_all_r27_group_i_reg(r27):
    for a in ("C5.2.3", "C5.2.4", "C5.2.7", "C5.2.9", "C5.2.10",
              "C5.12.6", "C5.12.9"):
        assert r27[a].tag.value == "REG"
        assert r27[a].issue == "2027 C Iss04"