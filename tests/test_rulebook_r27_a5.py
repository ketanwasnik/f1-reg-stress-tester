"""R27 variant A5 — shaped C5.2.8 deploy caps (Fork B).

Covers four things:
1. Depth-3 composition: r26 -> r27 -> r27_a5 loads, with correct per-article
   provenance, and the overlay touches ONLY C5.2.8.
2. The A5 entry is the project's first ASSUMED value and carries note + source
   (so it clears the non-REG audit).
3. Fork B construction is correct: active and power_limited_sector reproduce
   R26 verbatim; overtake_inactive / power_limited_quali re-anchor the plateau
   350 -> 300 while reusing the R26 taper; the high-speed divergence from the
   r27 flat baseline is present (the reason A5 exists).
4. Every A5 deploy value is <= C5.2.7 (375), so the store-raw-clip is inert.

The piecewise evaluator here mirrors the loader's documented convention
(half-open [in_min, in_max), output = slope*x + intercept, null = unbounded).
It doubles as the spec the Stage-3 physics layer must match.
"""

from __future__ import annotations

import math

import pytest

from stresstest.rulebook.audit import audit_rulebook
from stresstest.rulebook.loader import load_rulebook
from stresstest.rulebook.models import Tag

# Speeds (kph) at the construction's load-bearing points.
V_GRID = [200.0, 260.0, 290.0, 300.0, 310.0, 320.0, 337.5, 340.0, 345.0, 350.0, 360.0]


def _eval_pw(curve: dict, x: float) -> float:
    """Evaluate a piecewise_linear mapping at x, loader half-open convention."""
    assert curve["kind"] == "piecewise_linear"
    for seg in curve["segments"]:
        lo, hi = seg["in_min"], seg["in_max"]
        if (lo is None or x >= lo) and (hi is None or x < hi):
            return seg["slope"] * x + seg["intercept"]
    raise AssertionError(f"no segment covers x={x}")


# --- R26 effective deploy (R26 raw curve clipped by C5.2.7 = 350) -----------
# Fork B's claim is that A5 active/sector equal this effective R26 curve.


def _r26_effective(rb26, mode: str, v: float) -> float:
    raw = _eval_pw(rb26["C5.2.8"].value[mode], v)
    return min(raw, rb26["C5.2.7"].value)  # 350 in R26


# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def rb_a5():
    return load_rulebook("r27_a5")


@pytest.fixture(scope="module")
def rb26():
    return load_rulebook("r26")


# 1. composition -------------------------------------------------------------


def test_depth3_chain_loads(rb_a5):
    assert rb_a5.name == "R27_A5"
    assert "C5.2.8" in rb_a5.values


def test_c528_provenance_is_a5(rb_a5):
    assert rb_a5.provenance["C5.2.8"] == "r27_a5"


def test_r27_values_flow_through(rb_a5):
    # C5.2.7 was overlaid by r27 (375) and must survive into r27_a5.
    assert rb_a5["C5.2.7"].value == 375.0
    assert rb_a5.provenance["C5.2.7"] == "r27"


def test_r26_values_flow_through(rb_a5):
    # C5.2.5 is never overlaid -> stays r26.
    assert rb_a5.provenance["C5.2.5"] == "r26"


def test_overlay_touches_only_c528(rb_a5):
    touched = {a for a, layer in rb_a5.provenance.items() if layer == "r27_a5"}
    assert touched == {"C5.2.8"}


# 2. first non-REG value, audit-clean ---------------------------------------


def test_a5_is_assumed_with_note_and_source(rb_a5):
    tv = rb_a5["C5.2.8"]
    assert tv.tag is Tag.ASSUMED
    assert tv.note and tv.note.strip()
    assert tv.source and tv.source.strip()


def test_a5_passes_the_nonreg_audit(rb_a5):
    assert audit_rulebook(rb_a5) == []


# 3. Fork B construction -----------------------------------------------------


def test_active_equals_r26_effective(rb_a5, rb26):
    curve = rb_a5["C5.2.8"].value["overtake_active"]
    for v in V_GRID:
        assert math.isclose(_eval_pw(curve, v), _r26_effective(rb26, "overtake_active", v),
                             abs_tol=1e-9), f"active mismatch at {v}"


def test_sector_equals_r26_effective(rb_a5, rb26):
    curve = rb_a5["C5.2.8"].value["power_limited_sector"]
    for v in V_GRID:
        assert math.isclose(_eval_pw(curve, v), _r26_effective(rb26, "power_limited_sector", v),
                             abs_tol=1e-9), f"sector mismatch at {v}"


def test_inactive_reanchored_plateau_and_knee(rb_a5):
    curve = rb_a5["C5.2.8"].value["overtake_inactive"]
    # plateau lowered to 300, held below the 290->300 knee
    assert _eval_pw(curve, 260.0) == 300.0
    assert _eval_pw(curve, 299.9) == 300.0
    # taper takes over at 300 (1800-5v): 300->100 across 300..340
    assert math.isclose(_eval_pw(curve, 300.0), 300.0, abs_tol=1e-9)
    assert math.isclose(_eval_pw(curve, 320.0), 1800 - 5 * 320, abs_tol=1e-9)  # 200
    assert math.isclose(_eval_pw(curve, 340.0), 100.0, abs_tol=1e-9)
    assert math.isclose(_eval_pw(curve, 345.0), 0.0, abs_tol=1e-9)


def test_quali_reuses_inactive_shape(rb_a5):
    inactive = rb_a5["C5.2.8"].value["overtake_inactive"]
    quali = rb_a5["C5.2.8"].value["power_limited_quali"]
    for v in V_GRID:
        assert _eval_pw(quali, v) == _eval_pw(inactive, v), f"quali != inactive at {v}"


def test_highspeed_divergence_from_flat_baseline(rb_a5):
    # The reason A5 exists: at 350 kph OT-active, A5 restores the R26 cutoff
    # (~100 kW) where the r27 flat baseline holds 350 kW.
    rb_base = load_rulebook("r27")
    a5_active = _eval_pw(rb_a5["C5.2.8"].value["overtake_active"], 350.0)
    base_active = _eval_pw(rb_base["C5.2.8"].value["overtake_active"], 350.0)
    assert math.isclose(a5_active, 100.0, abs_tol=1e-9)
    assert math.isclose(base_active, 350.0, abs_tol=1e-9)
    assert base_active - a5_active == pytest.approx(250.0)


# 4. clip inert --------------------------------------------------------------


def test_all_a5_values_within_c527_ceiling(rb_a5):
    ceiling = rb_a5["C5.2.7"].value  # 375
    for mode, curve in rb_a5["C5.2.8"].value.items():
        for v in V_GRID:
            assert _eval_pw(curve, v) <= ceiling + 1e-9, f"{mode} exceeds 375 at {v}"