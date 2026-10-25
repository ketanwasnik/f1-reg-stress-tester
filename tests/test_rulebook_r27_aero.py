"""R27 delta overlay, group (ii): aero delta C3.10.10 (FW), C3.11.6 (RW).

Two changes per wing: transition time 400 -> 300 ms, and the mandatory
fail-safe dropped (true -> false). Both REG. Plus the a-priori transition-
distance delta bracket (Rule 13).
"""
import math
import pytest
from stresstest.rulebook.loader import load_rulebook

KPH = 1000.0 / 3600.0
AERO = ("C3.10.10", "C3.11.6")


@pytest.fixture(scope="module")
def r26():
    return load_rulebook("r26")


@pytest.fixture(scope="module")
def r27():
    return load_rulebook("r27")


def test_transition_time_reduced(r27):
    for a in AERO:
        assert r27[a].value["transition_time_ms"] == 300.0

def test_failsafe_dropped(r27):
    for a in AERO:
        assert r27[a].value["failure_returns_to_corner"] is False

def test_delta_vs_r26(r26, r27):
    for a in AERO:
        assert r26[a].value["transition_time_ms"] == 400.0
        assert r26[a].value["failure_returns_to_corner"] is True
        assert r27[a].value["transition_time_ms"] < r26[a].value["transition_time_ms"]
        # the fail-safe genuinely flips, not merely absent
        assert (r27[a].value["failure_returns_to_corner"]
                != r26[a].value["failure_returns_to_corner"])

def test_overlay_provenance(r27):
    for a in AERO:
        assert r27.provenance[a] == "r27"

def test_both_wings_still_identical_in_r27(r27):
    assert r27["C3.10.10"].value == r27["C3.11.6"].value

def test_reg_and_issue(r27):
    for a in AERO:
        assert r27[a].tag.value == "REG"
        assert r27[a].issue == "2027 C Iss04"

def test_transition_distance_delta_bracket(r26, r27):
    # mid-transition travel at 330 kph: R26 ~36.7 m, R27 ~27.5 m, delta ~9.2 m.
    v = 330.0 * KPH
    d26 = v * r26["C3.10.10"].value["transition_time_ms"] / 1000.0
    d27 = v * r27["C3.10.10"].value["transition_time_ms"] / 1000.0
    assert math.isclose(d26, 36.67, abs_tol=0.1)
    assert math.isclose(d27, 27.50, abs_tol=0.1)
    assert math.isclose(d26 - d27, 9.17, abs_tol=0.1)