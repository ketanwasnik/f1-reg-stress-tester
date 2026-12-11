"""gate2a_spoon.py pure helpers: projection onto a closed reference, the crossover
guard on a figure-eight, envelope, departure, window tests."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import gate2a_spoon as g  # noqa: E402


def _circle(r=500.0, n=400):
    th = np.linspace(0.0, 2 * np.pi, n, endpoint=False)
    x, y = r * np.cos(th), r * np.sin(th)
    s = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))])
    L = s[-1] + np.hypot(x[0] - x[-1], y[0] - y[-1])
    return x, y, s, L


def _eight(a=600.0, n=800):
    """Lemniscate of Gerono: crosses itself at the origin."""
    th = np.linspace(0.0, 2 * np.pi, n, endpoint=False) + np.pi / 2
    x, y = a * np.cos(th), a * np.sin(th) * np.cos(th)
    s = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))])
    L = s[-1] + np.hypot(x[0] - x[-1], y[0] - y[-1])
    return x, y, s, L


def test_project_on_and_off_the_line():
    x, y, s, L = _circle()
    sq, d = g.project(x, y, s, L, x[100], y[100])
    assert d < 1e-9 and sq == pytest.approx(s[100])
    sq, d = g.project(x, y, s, L, 1.02 * x[100], 1.02 * y[100])   # 10 m outside
    assert d == pytest.approx(10.0, abs=0.05) and sq == pytest.approx(s[100], abs=1.0)


def test_track_guard_keeps_the_branch_at_a_crossover():
    x, y, s, L = _eight()
    i0 = len(x) // 2                               # second pass through the crossing
    assert np.hypot(x[i0], y[i0]) < 1e-6
    path = np.arange(i0 - 40, i0 + 40)
    xq = x[path % len(x)] + 0.5
    yq = y[path % len(x)]
    sq, d = g.track(x, y, s, L, xq, yq, s0=s[i0 - 40])
    # unguarded, the crossing point is equally close to the other branch
    s_free, _ = g.project(x, y, s, L, x[i0], y[i0])
    assert min(abs(s_free - s[i0]), abs(s_free - s[0])) < 1.0
    prog, jump = g.progress(sq, L)
    assert jump < 30.0 and prog == pytest.approx(s[i0 + 39] - s[i0 - 40], rel=0.02)
    # without the guard, a point near the crossing may snap to the other branch:
    # the guarded track must stay on the path through it
    assert all(np.abs(((sq - s[path % len(x)]) + L / 2) % L - L / 2) < 5.0)


def test_progress_wraps():
    L = 1000.0
    prog, jump = g.progress([900.0, 950.0, 990.0, 20.0, 60.0], L)
    assert prog == pytest.approx(160.0) and jump == pytest.approx(50.0)


def test_envelope_and_departure():
    L = 100.0
    s = np.array([5.0, 25.0, 45.0, 65.0, 85.0, 6.0, 26.0])
    d = np.array([1.0, 2.0, 3.0, 2.0, 1.0, 1.5, 1.0])
    edges, env = g.envelope(s, d, L, bin_m=20.0)
    assert list(env) == [1.5, 2.0, 3.0, 2.0, 1.0]
    sc = np.array([10.0, 30.0, 50.0, 55.0, 70.0, 90.0])
    dc = np.array([1.0, 2.5, 9.0, 3.0, 9.0, 9.0])   # one isolated spike, then a run
    assert g.departure(sc, dc, env, bin_m=20.0, margin=2.0, n_consec=2) == 4
    assert g.departure(sc, dc * 0.1, env, bin_m=20.0) is None


def test_envelope_fills_empty_bins():
    edges, env = g.envelope(np.array([5.0]), np.array([4.0]), 100.0, bin_m=20.0)
    assert list(env) == [4.0] * 5


def test_window_helpers():
    L = 5807.0
    assert g.in_window(3000.0, 2875.0, 3771.0, L)
    assert not g.in_window(3800.0, 2875.0, 3771.0, L)
    assert g.in_window(100.0, 5457.0, 683.0, L)          # wrapping window
    assert g.boundary_gap(3760.0, 2875.0, 3771.0, L) == pytest.approx(11.0)
    assert g.boundary_gap(10.0, 5457.0, 683.0, L) == pytest.approx(360.0)