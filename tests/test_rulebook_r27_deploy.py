"""R27 delta overlay, group (iii): C5.2.8 flat deploy caps.

Baseline (A5=a, A1=artefact, A2-defer): three stated REG flat caps, encoded as
four keys (clause ii's 300 kW splits into the race-OT-off and quali-power-
limited cases). The OT-active quali-outside-power-limited cap is a deferred gap,
NOT encoded. Plus the a-priori R26-vs-R27 deploy comparison (Rule 13).
"""
import pytest
from stresstest.rulebook.loader import load_rulebook


def _flat(curve):
    """A flat cap: single segment, slope 0; return its constant value."""
    segs = curve["segments"]
    assert len(segs) == 1
    assert segs[0]["slope"] == 0.0
    return segs[0]["intercept"]


def _eval(curve, x):
    for s in curve["segments"]:
        lo, hi = s["in_min"], s["in_max"]
        if (lo is None or x >= lo) and (hi is None or x < hi):
            return s["slope"] * x + s["intercept"]
    return 0.0


@pytest.fixture(scope="module")
def r26():
    return load_rulebook("r26")


@pytest.fixture(scope="module")
def r27():
    return load_rulebook("r27")


# --- the three stated REG flat caps ------------------------------------

def test_flat_cap_values(r27):
    c = r27["C5.2.8"].value
    assert _flat(c["overtake_active"]) == 350.0
    assert _flat(c["overtake_inactive"]) == 300.0
    assert _flat(c["power_limited_quali"]) == 300.0
    assert _flat(c["power_limited_sector"]) == 250.0

def test_all_caps_are_flat(r27):
    for k in r27["C5.2.8"].value:
        _flat(r27["C5.2.8"].value[k])   # asserts single-segment slope 0

def test_reg_and_issue(r27):
    assert r27["C5.2.8"].tag.value == "REG"
    assert r27["C5.2.8"].issue == "2027 C Iss04"
    assert r27.provenance["C5.2.8"] == "r27"


# --- A2 deferral: the OT-active quali gap must NOT be encoded -----------

def test_a2_quali_cap_not_encoded(r27):
    # only the four stated keys; no quali-outside-power-limited OT cap.
    assert set(r27["C5.2.8"].value) == {
        "overtake_active", "overtake_inactive",
        "power_limited_quali", "power_limited_sector",
    }
    assert "overtake_active_quali" not in r27["C5.2.8"].value


# --- caps below the C5.2.7 ceiling (clip inert) ------------------------

def test_all_caps_below_ersk_ceiling(r27):
    ceiling = r27["C5.2.7"].value   # 375
    for k in r27["C5.2.8"].value:
        assert _flat(r27["C5.2.8"].value[k]) < ceiling


# --- a-priori: R26 taper vs R27 flat (Rule 13) -------------------------

def test_r27_compresses_active_inactive_gap(r27):
    c = r27["C5.2.8"].value
    gap = _flat(c["overtake_active"]) - _flat(c["overtake_inactive"])
    assert gap == 50.0                   # flat 50 kW at all speeds

def test_r27_removes_high_speed_cutoff(r26, r27):
    # at 350 kph R26 OT-active tapers to ~100 kW; R27 holds 350 flat.
    clip26 = r26["C5.2.7"].value
    a26 = min(_eval(r26["C5.2.8"].value["overtake_active"], 350.0), clip26)
    a27 = _flat(r27["C5.2.8"].value["overtake_active"])
    assert a26 < 150.0                   # R26 heavily tapered
    assert a27 == 350.0                  # R27 flat
    assert a27 - a26 > 200.0             # the ~250 kW high-speed divergence

def test_r26_active_inactive_gap_was_larger(r26):
    # sanity: R26's gap at 330 kph was 200 kW (what R27 compresses).
    clip = r26["C5.2.7"].value
    act = min(_eval(r26["C5.2.8"].value["overtake_active"], 330.0), clip)
    inact = min(_eval(r26["C5.2.8"].value["overtake_inactive"], 330.0), clip)
    assert act - inact == 200.0