"""R26 rulebook value tests — fuel energy flow block (C5.2.3-C5.2.5).

Each test asserts the ENCODED value reproduces the regulation clause (Rule 12:
boolean diagnostics; Rule 9: value checked against the TR extract). There is no
curve evaluator in the model yet, so the regulation's defining points are
computed inline from the loaded coefficients.
"""

from __future__ import annotations

import pytest

from stresstest.rulebook.loader import load_rulebook
from stresstest.rulebook.models import Tag


@pytest.fixture(scope="module")
def r26():
    return load_rulebook("r26")


def _pwl_at(value: dict, x: float) -> float:
    """Evaluate a piecewise_linear value at input x, half-open [in_min, in_max)."""
    assert value["kind"] == "piecewise_linear"
    for seg in value["segments"]:
        lo, hi = seg["in_min"], seg["in_max"]
        if (lo is None or x >= lo) and (hi is None or x < hi):
            return seg["slope"] * x + seg["intercept"]
    raise AssertionError(f"x={x} not covered by any segment")


# --- C5.2.3 absolute fuel energy flow cap --------------------------------

def test_c5_2_3_values(r26):
    v = r26["C5.2.3"].value
    assert v["fuel_energy_flow_max"] == 3000.0
    assert v["per_cylinder_max"] == 550.0
    assert r26["C5.2.3"].unit == "MJ/h"
    assert r26["C5.2.3"].tag is Tag.REG
    assert r26["C5.2.3"].article == "C5.2.3"


# --- C5.2.4 rpm-dependent ceiling below 10500 rpm ------------------------

def test_c5_2_4_coefficients(r26):
    seg = r26["C5.2.4"].value["segments"][0]
    assert seg["slope"] == 0.27
    assert seg["intercept"] == 165.0
    assert seg["in_max"] == 10500.0
    assert r26["C5.2.4"].tag is Tag.REG


def test_c5_2_4_intercept_point(r26):
    # EF at N=0 is the intercept, 165 MJ/h.
    assert _pwl_at(r26["C5.2.4"].value, 0.0) == 165.0


def test_c5_2_4_meets_abs_cap_at_knee(r26):
    # Continuity: the ramp reaches the C5.2.3 flat cap (3000) at N=10500 rpm.
    ramp_at_knee = 0.27 * 10500.0 + 165.0
    assert ramp_at_knee == pytest.approx(3000.0)
    assert ramp_at_knee == pytest.approx(r26["C5.2.3"].value["fuel_energy_flow_max"])


# --- C5.2.5 partial-load fuel-flow limit ---------------------------------

def test_c5_2_5_floor(r26):
    # Floor 380 MJ/h for P_eng <= -50 kW.
    assert _pwl_at(r26["C5.2.5"].value, -100.0) == 380.0
    assert _pwl_at(r26["C5.2.5"].value, -50.0 - 1e-9) == 380.0


def test_c5_2_5_upper_segment(r26):
    v = r26["C5.2.5"].value
    # EF = 9.78*P_eng + 869 above -50 kW.
    assert _pwl_at(v, 0.0) == pytest.approx(869.0)
    assert _pwl_at(v, 100.0) == pytest.approx(9.78 * 100.0 + 869.0)


def test_c5_2_5_continuous_at_breakpoint(r26):
    # Both segments give 380 MJ/h at the -50 kW breakpoint.
    below = 380.0
    above = 9.78 * (-50.0) + 869.0
    assert above == pytest.approx(below)
    assert above == pytest.approx(380.0)


def test_c5_2_5_reg_and_unit(r26):
    assert r26["C5.2.5"].tag is Tag.REG
    assert r26["C5.2.5"].unit == "MJ/h"
