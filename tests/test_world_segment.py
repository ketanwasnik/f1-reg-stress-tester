"""Segmentation verification on synthetic curvature (no network dependency)."""
import numpy as np
import pytest

from stresstest.world.segment import segment_track


def _track():
    s = np.linspace(0, 6000, 6000)

    def bump(c, amp, w):
        return amp * np.exp(-0.5 * ((s - c) / w) ** 2)

    kappa = bump(1000, 0.04, 40) - bump(3000, 0.02, 60) + bump(5000, 0.03, 50)
    return s, kappa


def test_corner_count_and_positions():
    s, k = _track()
    corners = [x for x in segment_track(s, k) if x.kind == "corner"]
    assert len(corners) == 3
    apex = sorted(c.apex_s for c in corners)
    assert abs(apex[0] - 1000) < 30 and abs(apex[1] - 3000) < 30 and abs(apex[2] - 5000) < 30


def test_corner_signs():
    s, k = _track()
    corners = {round(c.apex_s / 1000) * 1000: c
               for c in segment_track(s, k) if c.kind == "corner"}
    assert corners[1000].apex_kappa > 0
    assert corners[3000].apex_kappa < 0
    assert corners[5000].apex_kappa > 0


def test_apex_is_kappa_max():
    s, k = _track()
    for c in segment_track(s, k):
        if c.kind == "corner":
            seg = (s >= c.s0) & (s <= c.s1)
            assert abs(c.apex_kappa) == pytest.approx(np.abs(k[seg]).max(), rel=1e-9)


def test_flat_is_one_straight_no_corners():
    s = np.linspace(0, 3000, 3000)
    k = np.zeros_like(s)
    assert [x.kind for x in segment_track(s, k)] == ["straight"]


def test_min_straight_filters_short_gap():
    s = np.linspace(0, 2000, 4000)

    def bump(c, a, w):
        return a * np.exp(-0.5 * ((s - c) / w) ** 2)

    k = bump(900, 0.04, 25) + bump(1050, 0.04, 25)   # two corners ~150 m apart
    segs = segment_track(s, k, min_straight=300.0)
    between = [x for x in segs if x.kind == "straight" and 850 < x.apex_s < 1100]
    assert between == []


def test_r_corner_sensitivity():
    s, k = _track()
    c_few = sum(x.kind == "corner" for x in segment_track(s, k, r_corner=50.0))
    c_many = sum(x.kind == "corner" for x in segment_track(s, k, r_corner=400.0))
    assert c_many >= c_few


def _wrap_track():
    s = np.linspace(0, 6000, 6000)

    def bump(c, a, w):
        return a * np.exp(-0.5 * ((s - c) / w) ** 2)

    # corners mid-lap; a long straight straddles s=0
    kappa = bump(2000, 0.03, 50) - bump(3000, 0.04, 50) + bump(4000, 0.03, 50)
    return s, kappa


def test_periodic_main_straight_wraps_and_joins():
    s, k = _wrap_track()
    straights = [x for x in segment_track(s, k, periodic=True) if x.kind == "straight"]
    big = max(straights, key=lambda x: x.length)
    assert big.wraps and big.length > 3000   # joined across s=0, full length


def test_periodic_seam_corner_not_duplicated():
    s, k = _wrap_track()  # sharpest corner (at 3000) is the cut point
    corners = [x for x in segment_track(s, k, periodic=True) if x.kind == "corner"]
    assert len(corners) == 3
    sharp = min(corners, key=lambda c: c.apex_kappa)  # the -0.04 at 3000
    assert abs(sharp.apex_s - 3000) < 30


def test_non_periodic_does_not_join():
    s, k = _wrap_track()
    straights = [x for x in segment_track(s, k, periodic=False) if x.kind == "straight"]
    assert not any(x.wraps for x in straights)