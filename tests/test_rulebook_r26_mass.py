"""Per-article tests for R26 mass group: C4.1, C4.2, C4.5.2, C4.6.

Value assertions plus the axle-split structure check (factors sum < 1, the
unconstrained margin is ~2% of the minimum mass) (Rule 13).
"""
import math
import pytest
from stresstest.rulebook.loader import load_rulebook


@pytest.fixture(scope="module")
def rb():
    return load_rulebook("r26")


# --- C4.1 base minimum mass --------------------------------------------

def test_c41_values(rb):
    v = rb["C4.1"].value
    assert v["quali_sq_base"] == 726.0
    assert v["other_base"] == 724.0

def test_c41_quali_premium(rb):
    v = rb["C4.1"].value
    assert v["quali_sq_base"] - v["other_base"] == 2.0

def test_c41_unit_tag(rb):
    assert rb["C4.1"].unit == "kg"
    assert rb["C4.1"].tag.value == "REG"


# --- C4.2 axle factors -------------------------------------------------

def test_c42_values(rb):
    v = rb["C4.2"].value
    assert v["front_axle_factor"] == 0.44
    assert v["rear_axle_factor"] == 0.54

def test_c42_factors_sum_below_one(rb):
    v = rb["C4.2"].value
    s = v["front_axle_factor"] + v["rear_axle_factor"]
    assert s < 1.0
    assert math.isclose(s, 0.98, abs_tol=1e-9)

def test_c42_unconstrained_margin_bracket(rb):
    # the ~2% of Mmin left unconstrained between the axles.
    v = rb["C4.2"].value
    margin = 1.0 - (v["front_axle_factor"] + v["rear_axle_factor"])
    assert 0.015 < margin < 0.025         # ~2%

def test_c42_dimensionless(rb):
    assert rb["C4.2"].unit == "dimensionless"


# --- C4.5.2 driver + ballast -------------------------------------------

def test_c452_value(rb):
    assert rb["C4.5.2"].value == 82.0
    assert rb["C4.5.2"].unit == "kg"


# --- C4.6 heat hazard --------------------------------------------------

def test_c46_values(rb):
    v = rb["C4.6"].value
    assert v["heat_hazard_ttcs"] == 5.0
    assert v["heat_hazard_other"] == 2.0

def test_c46_ttcs_exceeds_other(rb):
    v = rb["C4.6"].value
    assert v["heat_hazard_ttcs"] > v["heat_hazard_other"]


# --- cross-article -----------------------------------------------------

def test_group_mass_all_reg(rb):
    for a in ("C4.1", "C4.2", "C4.5.2", "C4.6"):
        assert rb[a].tag.value == "REG"
        assert rb[a].issue == "2026 C Iss21"

def test_c47_not_encoded(rb):
    # Nominal Tyre Mass is FITTED-later (A7); it must NOT be in the rulebook yet.
    assert rb.get("C4.7") is None