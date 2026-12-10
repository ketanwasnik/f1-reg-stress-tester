"""post_figures.py pure helpers: envelope start choice, rule-step waterfall, lap kinds,
wall-time statistics, forecast row lookup."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import post_figures as pf  # noqa: E402


def _env(phi, ok=True):
    return dict(phi=phi, failed=not ok, success=ok)


def test_pick_env_max_and_min_skip_failures():
    c = {"ref": _env(90.0), "xs": _env(91.0), "zz": _env(99.0, ok=False)}
    assert pf.pick_env(c, "max")[0] == "xs"
    assert pf.pick_env(c, "min")[0] == "ref"
    assert pf.pick_env({"ref": None, "xs": _env(1.0, ok=False)}, "max") == (None, None)


def test_rule_steps_sum_to_total():
    lap = {"r26": 91912.0, "r27": 91324.0, "r26_l_fuel": 91366.6, "r26_l_deploy": 92095.0,
           "r26_l_soc": 91652.5, "r26_l_ers": 91839.9}
    steps, total = pf.rule_steps(lap)
    assert total == pytest.approx(-588.0)
    assert [s for s, _ in steps] == list(pf.RUNGS) + ["interaction"]
    assert sum(d for _, d in steps) == pytest.approx(total)
    assert dict(steps)["r26_l_fuel"] == pytest.approx(-545.4)


def test_kind_of():
    assert pf.kind_of("data/envelope/ladder_monza_W06/fast/x.npz") == "envelope"
    assert pf.kind_of("data\\mesh_conv\\monza\\fast\\R27-x\\free\\a.npz").startswith("free")
    assert pf.kind_of("data/mesh_conv/monza/fast/R27-x/ds6_r4_base.npz") == "reference"


def test_wall_stats():
    tot, med, mx = pf.wall_stats([60.0, 120.0, 7200.0])
    assert tot == pytest.approx(7380.0 / 3600.0)
    assert med == pytest.approx(2.0) and mx == pytest.approx(2.0)


def test_row_values():
    rows = [dict(id="D2", circuit="monza", cap=8.5, values={"fast": 0.387, "slow": -1.331},
                 flags=["W55[fast]"]),
            dict(id="L1", circuit="monza", cap=8.5, values={"fast": 46.4, "slow": 5.6}, flags=[])]
    assert pf.row_values(rows, "D2") == {("monza", 8.5): (0.387, -1.331, ["W55[fast]"])}


def test_f4_record_matches_ladder_report3_signs():
    for w in ("fast", "slow"):
        r = pf.F4_RECORD[w]
        assert r["r26_l_fuel"] < 0 < r["r26_l_deploy"] and r["r26_l_soc"] < 0 > r["r26_l_ers"]


def test_window_axis_wraps_the_start_finish_line():
    import numpy as np
    s = np.linspace(0.0, 1000.0, 101)              # 100 distinct nodes, 10 m apart
    nodes = np.r_[np.arange(95, 100), np.arange(0, 6)]   # 950 m -> 50 m, crosses 0
    x, m, wl = pf.window_axis(s, nodes, 100.0, 20.0)
    assert wl == pytest.approx(100.0)
    assert x[95] == pytest.approx(0.0) and x[5] == pytest.approx(100.0)
    assert x[85] == pytest.approx(-100.0) and x[7] == pytest.approx(120.0)
    assert m.sum() == 23 and not m[50]


def test_window_axis_plain_window():
    import numpy as np
    s = np.linspace(0.0, 1000.0, 101)
    x, m, wl = pf.window_axis(s, np.arange(40, 61), 50.0, 0.0)
    assert wl == pytest.approx(200.0) and x[40] == pytest.approx(0.0)
    assert m.sum() == 26 and x[m].min() == pytest.approx(-50.0)


def test_start_spread():
    pts = pf.start_spread({"base": 94.825, "wref": 94.779, "pert": 94.841})
    assert pts[0] == ("wref", 0.0)
    assert [k for k, _ in pts] == ["wref", "base", "pert"]
    assert pts[1][1] == pytest.approx(46.0) and pts[2][1] == pytest.approx(62.0)
    assert pf.start_spread({}) == []


def test_car_points_along_heading():
    import numpy as np
    for h in (0.0, np.pi / 2, -2.3):
        parts = dict((k, xy) for k, xy in pf.car_polygons(10.0, 20.0, h, 100.0)[:1])
        nose = parts["body"][0]
        assert nose == pytest.approx([10.0 + 50.0 * np.cos(h), 20.0 + 50.0 * np.sin(h)])
    xs = np.concatenate([xy[:, 0] for _, xy in pf.car_polygons(0.0, 0.0, 0.0, 1.0)])
    assert xs.max() == pytest.approx(0.50) and xs.min() == pytest.approx(-0.50)


def test_heading_follows_increasing_distance():
    import numpy as np
    th = np.linspace(0.0, 2 * np.pi, 360, endpoint=False)     # anticlockwise circle
    x, y = np.cos(th), np.sin(th)
    assert pf.heading_at(x, y, 0) == pytest.approx(np.pi / 2, abs=1e-3)   # moving +y
    xr, yr = np.roll(x[::-1], 1), np.roll(y[::-1], 1)          # clockwise, node 0 at 0 deg
    assert pf.heading_at(xr, yr, 0) == pytest.approx(-np.pi / 2, abs=1e-3)


def test_flag_is_chequered():
    sq = pf.flag_squares(0.0, 0.0, 1.0)
    assert len(sq) == 12
    col = {xy: c for xy, c in sq}
    assert col[(0.0, 0.0)] == "k" and col[(1.0, 0.0)] == "white" and col[(1.0, 1.0)] == "k"