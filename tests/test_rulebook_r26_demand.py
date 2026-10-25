"""Per-article tests for R26 group 5: C5.12.3 (min torque floor), C5.13.1
(pedal-to-demand latency).

Value assertions plus the two engineering readouts bracketed a-priori
(Rule 13): the torque floor as a braking-power ceiling P = |T|*omega, and
the latency as a control-lag distance d = v*t.
"""
import math
import pytest
from stresstest.rulebook.loader import load_rulebook

G = 9.81
KPH = 1000.0 / 3600.0


@pytest.fixture(scope="module")
def rb():
    return load_rulebook("r26")


def _tmin(seg, N):
    return seg["slope"] * N + seg["intercept"]


# --- C5.12.3 min torque floor ------------------------------------------

def test_c5123_shape_and_tag(rb):
    tv = rb["C5.12.3"]
    assert tv.unit == "Nm"
    assert tv.tag.value == "REG"
    v = tv.value
    assert v["kind"] == "piecewise_linear"
    assert v["input"] == "N"
    assert len(v["segments"]) == 1

def test_c5123_coefficients(rb):
    seg = rb["C5.12.3"].value["segments"][0]
    assert seg["slope"] == -0.0027
    assert seg["intercept"] == -30.0
    assert seg["in_min"] == 0.0
    assert seg["in_max"] is None

def test_c5123_endpoint_values(rb):
    seg = rb["C5.12.3"].value["segments"][0]
    assert _tmin(seg, 0) == -30.0
    assert math.isclose(_tmin(seg, 15000), -70.5, abs_tol=1e-9)

def test_c5123_floor_is_negative_everywhere(rb):
    seg = rb["C5.12.3"].value["segments"][0]
    for N in (0, 5000, 10000, 15000):
        assert _tmin(seg, N) < 0.0

def test_c5123_braking_power_ceiling_bracket(rb):
    # P = |T_min|*omega, omega = 2*pi*N/60, at 15000 rpm.
    seg = rb["C5.12.3"].value["segments"][0]
    N = 15000.0
    T = abs(_tmin(seg, N))
    omega = N * 2 * math.pi / 60.0
    P_kW = T * omega / 1000.0
    assert 105.0 < P_kW < 115.0          # ~110.7 kW
    assert math.isclose(P_kW, 110.7, abs_tol=0.5)


# --- C5.13.1 pedal-to-demand latency -----------------------------------

def test_c5131_value(rb):
    tv = rb["C5.13.1"]
    assert tv.value == 50.0
    assert tv.unit == "ms"
    assert tv.tag.value == "REG"

def test_c5131_control_lag_distance_bracket(rb):
    # d = v*t at 330 kph with the 50 ms latency.
    t = rb["C5.13.1"].value / 1000.0    # ms -> s
    v = 330.0 * KPH
    d = v * t
    assert 4.3 < d < 4.8                 # ~4.58 m
    assert math.isclose(d, 4.58, abs_tol=0.05)


# --- cross-article -----------------------------------------------------

def test_group5_all_reg(rb):
    for a in ("C5.12.3", "C5.13.1"):
        assert rb[a].tag.value == "REG"
        assert rb[a].issue == "2026 C Iss21"