"""R26 rulebook value tests — ERS-K power limits (C5.2.7, C5.2.8).

Store-raw-clip-in-physics (decision this chunk): C5.2.8 holds the TR deploy
curves verbatim; the effective deploy cap is min(curve, C5.2.7). Tests assert
BOTH the raw coefficients (Rule 9: encode the clause) and the clipped knees and
the 330 kph Overtake asymmetry (Rule 13: an a-priori hypothesis the rulebook
suggests — here tested, never asserted in production code).
"""

from __future__ import annotations

import pytest

from stresstest.rulebook.loader import load_rulebook
from stresstest.rulebook.models import Tag


@pytest.fixture(scope="module")
def r26():
    return load_rulebook("r26")


def _pwl_at(curve: dict, x: float) -> float:
    for seg in curve["segments"]:
        lo, hi = seg["in_min"], seg["in_max"]
        if (lo is None or x >= lo) and (hi is None or x < hi):
            return seg["slope"] * x + seg["intercept"]
    raise AssertionError(f"x={x} not covered by any segment")


def _deploy(r26, state: str, v: float) -> float:
    """Effective deploy cap = min(raw C5.2.8 curve, C5.2.7 absolute cap)."""
    cap = r26["C5.2.7"].value
    raw = _pwl_at(r26["C5.2.8"].value[state], v)
    return min(raw, cap)


# --- C5.2.7 absolute ERS-K cap -------------------------------------------

def test_c5_2_7_value(r26):
    assert r26["C5.2.7"].value == 350.0
    assert r26["C5.2.7"].unit == "kW"
    assert r26["C5.2.7"].tag is Tag.REG


# --- C5.2.8 raw coefficients reproduce the clause ------------------------

def test_c5_2_8_overtake_inactive_raw(r26):
    c = r26["C5.2.8"].value["overtake_inactive"]
    assert _pwl_at(c, 0.0) == 1800.0                 # 1800 - 5*0
    assert _pwl_at(c, 340.0) == pytest.approx(100.0)  # continuous 1800-5*340
    assert _pwl_at(c, 345.0) == 0.0


def test_c5_2_8_overtake_active_raw(r26):
    c = r26["C5.2.8"].value["overtake_active"]
    assert _pwl_at(c, 0.0) == 7100.0
    assert _pwl_at(c, 355.0) == 0.0


def test_c5_2_8_power_limited_sector_raw(r26):
    c = r26["C5.2.8"].value["power_limited_sector"]
    assert _pwl_at(c, 0.0) == 250.0
    assert _pwl_at(c, 310.0 - 1e-9) == 250.0
    assert _pwl_at(c, 310.0) == pytest.approx(250.0)  # continuous with 1800-5*310
    assert _pwl_at(c, 345.0) == 0.0


def test_c5_2_8_tag_unit(r26):
    assert r26["C5.2.8"].tag is Tag.REG
    assert r26["C5.2.8"].unit == "kW"


# --- Clipped knees (store-raw-clip-in-physics) ---------------------------

def test_overtake_inactive_knee_290(r26):
    # raw 1800-5v equals the 350 kW cap at v=290; below that the cap binds.
    assert _pwl_at(r26["C5.2.8"].value["overtake_inactive"], 290.0) == pytest.approx(350.0)
    assert _deploy(r26, "overtake_inactive", 200.0) == 350.0       # clipped
    assert _deploy(r26, "overtake_inactive", 300.0) == pytest.approx(300.0)  # raw below cap


def test_overtake_active_knee_337p5(r26):
    assert _pwl_at(r26["C5.2.8"].value["overtake_active"], 337.5) == pytest.approx(350.0)
    assert _deploy(r26, "overtake_active", 300.0) == 350.0          # clipped (raw 1100)


# --- a-priori Overtake asymmetry at 330 kph (Rule 13) --------------------

def test_overtake_asymmetry_330(r26):
    inactive = _deploy(r26, "overtake_inactive", 330.0)
    active = _deploy(r26, "overtake_active", 330.0)
    assert inactive == pytest.approx(150.0)   # 1800 - 5*330
    assert active == pytest.approx(350.0)      # min(7100 - 20*330 = 500, 350)
    assert active - inactive == pytest.approx(200.0)