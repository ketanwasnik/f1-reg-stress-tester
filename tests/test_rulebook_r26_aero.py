"""Per-article tests for R26 aero group: C3.10.10 (FW), C3.11.6 (RW).

Value assertions (transition time + failure flag, both wings) plus the
engineering readout: mid-transition travel distance d = v*t (Rule 13).
"""
import math
import pytest
from stresstest.rulebook.loader import load_rulebook

KPH = 1000.0 / 3600.0
AERO = ("C3.10.10", "C3.11.6")


@pytest.fixture(scope="module")
def rb():
    return load_rulebook("r26")


def test_both_wings_transition_time(rb):
    for a in AERO:
        assert rb[a].value["transition_time_ms"] == 400.0

def test_both_wings_failsafe_flag(rb):
    for a in AERO:
        assert rb[a].value["failure_returns_to_corner"] is True

def test_both_wings_mixed_unit_reg(rb):
    for a in AERO:
        assert rb[a].unit == "mixed"
        assert rb[a].tag.value == "REG"
        assert rb[a].issue == "2026 C Iss21"

def test_fw_rw_identical_in_r26(rb):
    assert rb["C3.10.10"].value == rb["C3.11.6"].value

def test_separate_article_keys(rb):
    # two distinct entries, each self-consistent (loader checks key==article).
    assert rb["C3.10.10"].article == "C3.10.10"
    assert rb["C3.11.6"].article == "C3.11.6"

def test_transition_distance_bracket(rb):
    # d = v*t at 330 kph with the 400 ms transition.
    t = rb["C3.10.10"].value["transition_time_ms"] / 1000.0   # ms -> s
    v = 330.0 * KPH
    d = v * t
    assert 35.0 < d < 38.0                 # ~36.7 m
    assert math.isclose(d, 36.67, abs_tol=0.1)