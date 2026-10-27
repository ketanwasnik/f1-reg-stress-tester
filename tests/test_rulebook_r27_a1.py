"""R27 variant A1 — retained-R26-sector-taper reading of C5.2.8 (A1-narrow).

Covers:
1. Depth-3 composition: r26 -> r27 -> r27_a1 loads, correct per-article
   provenance, overlay touches ONLY C5.2.8.
2. A1 is REG (not ASSUMED) and the real version on disk is audit-clean.
3. A1-narrow construction:
   - overtake_active / overtake_inactive / power_limited_quali reproduce the
     r27 flat caps VERBATIM (350 / 300 / 300);
   - power_limited_sector reverts to the R26 clause-iii taper, IDENTICAL to the
     A5 sector curve;
   - A1 differs from the r27 baseline in power_limited_sector ONLY;
   - A1 differs from r27_a5 in the overtake modes + quali ONLY (sector agrees).
4. Every A1 deploy value <= C5.2.7 (375) -> store-raw-clip inert.

Piecewise convention mirrors the loader: half-open [in_min, in_max),
output = slope*x + intercept, null = unbounded.
"""

from __future__ import annotations

import math

import pytest

from stresstest.rulebook.audit import audit_rulebook
from stresstest.rulebook.loader import load_rulebook
from stresstest.rulebook.models import Tag

V_GRID = [200.0, 260.0, 290.0, 300.0, 310.0, 320.0, 330.0, 337.5,
          340.0, 342.0, 345.0, 350.0, 360.0]


def _eval_pw(curve: dict, x: float) -> float:
    assert curve["kind"] == "piecewise_linear"
    for seg in curve["segments"]:
        lo, hi = seg["in_min"], seg["in_max"]
        if (lo is None or x >= lo) and (hi is None or x < hi):
            return seg["slope"] * x + seg["intercept"]
    raise AssertionError(f"no segment covers x={x}")


@pytest.fixture(scope="module")
def rb_a1():
    return load_rulebook("r27_a1")


@pytest.fixture(scope="module")
def rb_base():
    return load_rulebook("r27")


@pytest.fixture(scope="module")
def rb_a5():
    return load_rulebook("r27_a5")


# 1. composition -------------------------------------------------------------

def test_depth3_chain_loads(rb_a1):
    assert rb_a1.name == "R27_A1"
    assert "C5.2.8" in rb_a1.values


def test_c528_provenance_is_a1(rb_a1):
    assert rb_a1.provenance["C5.2.8"] == "r27_a1"


def test_r27_values_flow_through(rb_a1):
    # C5.2.7 was overlaid by r27 (375) and must survive into r27_a1.
    assert rb_a1["C5.2.7"].value == 375.0
    assert rb_a1.provenance["C5.2.7"] == "r27"


def test_r26_values_flow_through(rb_a1):
    # C5.2.5 is never overlaid -> stays r26.
    assert rb_a1.provenance["C5.2.5"] == "r26"


def test_overlay_touches_only_c528(rb_a1):
    touched = {a for a, layer in rb_a1.provenance.items() if layer == "r27_a1"}
    assert touched == {"C5.2.8"}


# 2. REG, audit-clean --------------------------------------------------------

def test_a1_is_reg(rb_a1):
    assert rb_a1["C5.2.8"].tag is Tag.REG


def test_a1_passes_the_nonreg_audit(rb_a1):
    # REG is exempt, so this is trivially clean — the point is the real version
    # on disk has no accidental non-REG leakage.
    assert audit_rulebook(rb_a1) == []


# 3. A1-narrow construction --------------------------------------------------

def test_overtake_modes_and_quali_are_flat_r27_caps(rb_a1):
    a1 = rb_a1["C5.2.8"].value
    for v in V_GRID:
        assert _eval_pw(a1["overtake_active"], v) == 350.0, f"active != 350 at {v}"
        assert _eval_pw(a1["overtake_inactive"], v) == 300.0, f"inactive != 300 at {v}"
        assert _eval_pw(a1["power_limited_quali"], v) == 300.0, f"quali != 300 at {v}"


def test_sector_is_r26_clause_iii_taper(rb_a1):
    curve = rb_a1["C5.2.8"].value["power_limited_sector"]
    assert _eval_pw(curve, 300.0) == 250.0            # flat 250 below 310
    assert _eval_pw(curve, 309.9) == 250.0
    assert math.isclose(_eval_pw(curve, 310.0), 1800 - 5 * 310, abs_tol=1e-9)   # 250
    assert math.isclose(_eval_pw(curve, 330.0), 1800 - 5 * 330, abs_tol=1e-9)   # 150
    assert math.isclose(_eval_pw(curve, 340.0), 6900 - 20 * 340, abs_tol=1e-9)  # 100
    assert math.isclose(_eval_pw(curve, 342.0), 6900 - 20 * 342, abs_tol=1e-9)  # 60
    assert math.isclose(_eval_pw(curve, 345.0), 0.0, abs_tol=1e-9)
    assert math.isclose(_eval_pw(curve, 360.0), 0.0, abs_tol=1e-9)


def test_sector_identical_to_a5_sector(rb_a1, rb_a5):
    a1_sec = rb_a1["C5.2.8"].value["power_limited_sector"]
    a5_sec = rb_a5["C5.2.8"].value["power_limited_sector"]
    for v in V_GRID:
        assert math.isclose(_eval_pw(a1_sec, v), _eval_pw(a5_sec, v), abs_tol=1e-9), \
            f"A1 sector != A5 sector at {v}"


def test_a1_differs_from_baseline_in_sector_only(rb_a1, rb_base):
    a1 = rb_a1["C5.2.8"].value
    base = rb_base["C5.2.8"].value
    # non-sector modes identical to baseline
    for mode in ("overtake_active", "overtake_inactive", "power_limited_quali"):
        for v in V_GRID:
            assert math.isclose(_eval_pw(a1[mode], v), _eval_pw(base[mode], v), abs_tol=1e-9), \
                f"{mode} diverges from baseline at {v}"
    # sector differs (taper vs flat 250), and A1 never EXCEEDS the flat baseline
    deltas = [_eval_pw(a1["power_limited_sector"], v) - _eval_pw(base["power_limited_sector"], v)
              for v in V_GRID]
    assert any(abs(d) > 1e-9 for d in deltas), "sector should differ from baseline"
    assert all(d <= 1e-9 for d in deltas), "A1 sector should never exceed flat 250 baseline"


def test_a1_differs_from_a5_in_overtake_and_quali_only(rb_a1, rb_a5):
    a1 = rb_a1["C5.2.8"].value
    a5 = rb_a5["C5.2.8"].value
    # overtake/quali: A1 flat caps vs A5 R26-shaped taper -> differ at high speed
    assert _eval_pw(a1["overtake_active"], 350.0) != _eval_pw(a5["overtake_active"], 350.0)
    assert _eval_pw(a1["overtake_inactive"], 330.0) != _eval_pw(a5["overtake_inactive"], 330.0)
    assert _eval_pw(a1["power_limited_quali"], 330.0) != _eval_pw(a5["power_limited_quali"], 330.0)
    # sector agrees everywhere (asserted here too for the "only" claim)
    for v in V_GRID:
        assert math.isclose(_eval_pw(a1["power_limited_sector"], v),
                            _eval_pw(a5["power_limited_sector"], v), abs_tol=1e-9)


# 4. clip inert --------------------------------------------------------------

def test_all_a1_values_within_c527_ceiling(rb_a1):
    ceiling = rb_a1["C5.2.7"].value  # 375
    for mode, curve in rb_a1["C5.2.8"].value.items():
        for v in V_GRID:
            assert _eval_pw(curve, v) <= ceiling + 1e-9, f"{mode} exceeds 375 at {v}"