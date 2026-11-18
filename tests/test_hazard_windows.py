"""Hazard-window verification on synthetic curvature (no network dependency).

Synthetic 6000 m lap, s = 0 mid-straight. Grip mu = 1.657, q_l = 3.323, m = 770 kg
-> flat limit mu q_l / m = 0.00715 1/m (R ~ 140 m). Measured speed 90 m/s
everywhere except a slow section 2540..3450 m held at 60 m/s (it starts before
the 2560 m chicane apex: a car leaves a non-flat apex slow, not at top speed).

  apex [m]  kappa [1/m]  v_c [m/s]  approach max  class
  1000      0.050        11.5       90            non-flat (hairpin)
  2500      0.030        15.6       90            non-flat (chicane, left)
  2560     -0.030        15.6       90            non-flat (chicane, right)
  3000      0.010468     70.0       60            flat: v_c below the lap top speed
                                                  but above its own approach
  3500      0.006        inf        60..90        flat at any speed (R 167 m)
  4000      0.0075       ~216       90            flat (v_c above approach)
  4500      0.020        ~35.6      90            non-flat

Expected (pre-registered): 4 windows 1000->2500, 2500->2560 (the chicane: short
but a real braking pair), 2560->4500 (spanning both flat kinks), 4500->1000 (wraps);
nodes unique and contiguous in travel order; the detection-cutoff guard raises.
"""
import numpy as np
import pytest

from stresstest.hazard.windows import (MIN_NODES, corner_speed, hazard_windows,
                                      window_nodes)
from stresstest.world.segment import segment_track

L = 6000.0
M, MU, QL, G = 770.0, 1.657, 3.323, 9.81
V_TOP, V_SLOW = 90.0, 60.0           # m/s; measured speed, slow section 2540..3450 m
K3000 = (MU * G * M / 70.0 ** 2 + MU * QL) / M   # v_c = 70 m/s exactly
R_DETECT = 200.0


def _world():
    s = np.linspace(0.0, L, 6001)

    def bump(c, amp, w):
        d = (s - c + L / 2) % L - L / 2          # periodic distance
        return amp * np.exp(-0.5 * (d / w) ** 2)

    kappa = (bump(1000, 0.05, 30) + bump(2500, 0.03, 15) - bump(2560, 0.03, 15)
             + bump(3000, K3000, 20) + bump(3500, 0.006, 40) + bump(4000, 0.0075, 40)
             + bump(4500, 0.02, 40))
    return s, kappa


def _meas(v_top=V_TOP, hole=None):
    s = np.linspace(0.0, L, 3001)
    v = np.full_like(s, v_top)
    v[(s >= 2540) & (s <= 3450)] = V_SLOW
    if hole is not None:                       # telemetry hole (flatline removed)
        keep = (s < hole[0]) | (s > hole[1])
        s, v = s[keep], v[keep]
    return s, v


def _wins(mesh_n=1001, scale=1.0, v_top=V_TOP, hole=None, **over):
    s, k = _world()
    segs = segment_track(s, k, r_corner=R_DETECT)
    mesh = np.linspace(0.0, L * scale, mesh_n)
    sm, vm = _meas(v_top, hole)
    kw = dict(m=M, mu=MU, q_l=QL, s_meas=sm * scale, v_meas=vm, g=G,
              r_detect=R_DETECT, scale=scale)
    kw.update(over)
    return hazard_windows(segs, mesh, L * scale, **kw), segs, mesh


@pytest.fixture(scope="module")
def wins():
    return _wins()


def test_corner_speed_formula():
    k = 0.02
    exp = np.sqrt(MU * G * M / (M * k - MU * QL))
    assert float(corner_speed(k, M, MU, QL, G)) == pytest.approx(exp, rel=1e-12)
    assert np.isinf(corner_speed(0.9 * MU * QL / M, M, MU, QL, G))
    # v_c is exactly where the friction circle is saturated
    vc = float(corner_speed(k, M, MU, QL, G))
    assert M * vc ** 2 * k == pytest.approx(MU * (M * G + QL * vc ** 2), rel=1e-12)


def test_kinks_are_detected_but_flat(wins):
    _, segs, _ = wins
    apexes = [round(c.apex_s) for c in segs if c.kind == "corner"]
    for c in (3000, 3500, 4000):                              # all detected
        assert any(abs(a - c) < 10 for a in apexes)


def test_approach_ceiling_not_lap_top_speed(wins):
    # the 3000 m corner: v_c 70 < lap top speed 90 but > its approach max 60 -> flat
    (w, _, _), _, _ = wins
    assert not any(abs(x.apex_in - 3000) < 5 or abs(x.apex_out - 3000) < 5 for x in w)


def test_windows_bounded_by_non_flat_corners(wins):
    (w, dropped, _), _, _ = wins
    assert not dropped
    pairs = sorted((round(x.apex_in), round(x.apex_out)) for x in w)
    exp = sorted([(1000, 2500), (2500, 2560), (2560, 4500), (4500, 1000)])
    assert len(pairs) == 4
    for (a, b), (ea, eb) in zip(pairs, exp):
        assert abs(a - ea) < 5 and abs(b - eb) < 5


def test_exactly_one_window_wraps(wins):
    (w, _, _), _, _ = wins
    assert sum(x.wraps for x in w) == 1
    wr = next(x for x in w if x.wraps)
    assert wr.window_len == pytest.approx((L - wr.apex_in) + wr.apex_out)


def test_nodes_unique_contiguous_travel_order(wins):
    (w, _, _), _, mesh = wins
    n = len(mesh) - 1
    for x in w:
        assert len(np.unique(x.nodes)) == len(x.nodes) >= MIN_NODES
        assert x.nodes.min() >= 0 and x.nodes.max() <= n - 1
        assert np.all(np.mod(np.diff(x.nodes), n) == 1)


def test_window_length_matches_nodes(wins):
    (w, _, _), _, mesh = wins
    h = mesh[1] - mesh[0]
    for x in w:
        assert abs((len(x.nodes) - 1) * h - x.window_len) <= 2 * h


def test_faster_approach_makes_a_braking_corner():
    # measured 250 m/s outside the slow section: the 4000 m kink (v_c ~216) now
    # forces braking; the 3000 m corner keeps its 60 m/s approach and stays flat
    (w, _, _), _, _ = _wins(v_top=250.0)
    assert len(w) == 5
    assert any(abs(x.apex_out - 4000) < 5 for x in w)
    assert not any(abs(x.apex_out - 3000) < 5 for x in w)


def test_short_window_dropped_and_reported():
    (w, dropped, _), _, _ = _wins(mesh_n=101)    # 60 m mesh: the chicane has < 3 nodes
    assert len(dropped) == 1
    a_in, a_out, n = dropped[0]
    assert abs(a_in - 2500) < 5 and abs(a_out - 2560) < 5 and n < MIN_NODES
    assert len(w) == 3


def test_scale_maps_axis():
    (w, _, _), _, _ = _wins(scale=1.01)
    assert min(x.apex_in for x in w) == pytest.approx(1000 * 1.01, abs=5)


def test_detection_cutoff_guard():
    with pytest.raises(ValueError, match="detection cutoff"):
        _wins(r_detect=100.0)                # 1/100 > mu q_l / m


def test_no_unmeasured_on_full_trace(wins):
    (_, _, unmeasured), _, _ = wins
    assert unmeasured == []


def test_hole_defaults_to_non_flat_and_is_reported():
    # hole over the 3500 AND 4000 m approaches: the 4000 m corner (v_c ~216, flat
    # on a 90 m/s approach) has no data, so it bounds a window and is reported;
    # the 3500 m kink (v_c = inf) stays flat and is not reported, data or not
    (w, _, unmeasured), _, _ = _wins(hole=(3100.0, 3950.0))
    assert [round(a) for a, _ in unmeasured] == [4000]
    assert len(w) == 5
    assert any(abs(x.apex_out - 4000) < 5 for x in w)
    assert not any(abs(x.apex_out - 3500) < 5 for x in w)


def test_hole_never_reads_as_flat():
    # a partial approach (data only at its start) must not be trusted: a hole
    # covering most of the 4500 m approach still leaves it non-flat and flagged
    (w, _, unmeasured), _, _ = _wins(hole=(4100.0, 4450.0))
    assert any(abs(a - 4500) < 5 for a, _ in unmeasured)
    assert any(abs(x.apex_out - 4500) < 5 for x in w)

# ---- window_nodes: a window is its apex interval, mapped onto any mesh ----

def test_window_nodes_reproduces_every_window(wins):
    """hazard_windows builds its nodes through window_nodes: same nodes, wrap flag and
    length from the apexes alone (the identity the ds-4 mesh-bias check relies on)."""
    (ws, _, _), _, mesh = wins
    for w in ws:
        idx, wraps, wlen = window_nodes(w.apex_in, w.apex_out, mesh, L)
        assert np.array_equal(idx, w.nodes)
        assert wraps == w.wraps
        assert wlen == pytest.approx(w.window_len)


@pytest.mark.parametrize("n_fine", [1501, 2001, 1000])
def test_window_nodes_on_a_finer_mesh(wins, n_fine):
    """On a finer (or closing-node-free) mesh every node lies inside the apex interval
    and the first / last node is within one fine spacing of the apexes."""
    (ws, _, _), _, _ = wins
    fine = np.linspace(0.0, L, n_fine)
    h = fine[1] - fine[0]
    for w in ws:
        idx, wraps, _ = window_nodes(w.apex_in, w.apex_out, fine, L)
        sn = fine[idx]
        assert idx.max() < (n_fine - 1 if np.isclose(fine[-1], L) else n_fine)
        if wraps:
            assert np.all((sn >= w.apex_in) | (sn <= w.apex_out))
        else:
            assert np.all((sn >= w.apex_in) & (sn <= w.apex_out))
        assert np.mod(sn[0] - w.apex_in, L) < h + 1e-9
        assert np.mod(w.apex_out - sn[-1], L) < h + 1e-9
        assert len(np.unique(idx)) == len(idx)


def test_window_nodes_wrap_by_hand():
    """Hand-made wrap: mesh 0..100 step 10, apexes 85 -> 15: nodes 90, 0, 10 in
    travel order (node 100 = node 0 is not repeated); length 30 m."""
    mesh = np.arange(0.0, 101.0, 10.0)
    idx, wraps, wlen = window_nodes(85.0, 15.0, mesh, 100.0)
    assert wraps and wlen == pytest.approx(30.0)
    assert list(idx) == [9, 0, 1]
    idx, wraps, wlen = window_nodes(15.0, 45.0, mesh, 100.0)
    assert not wraps and list(idx) == [2, 3, 4] and wlen == pytest.approx(30.0)
    idx, _, _ = window_nodes(20.0, 40.0, mesh, 100.0)     # apexes ON nodes: inclusive
    assert list(idx) == [2, 3, 4]
    idx, wraps, _ = window_nodes(80.0, 20.0, mesh, 100.0)  # wrap, apexes ON nodes
    assert wraps and list(idx) == [8, 9, 0, 1, 2]