"""Offline tests of the OpenF1 lap loaders (the API call is replaced by fake JSON)."""
import numpy as np
import pytest

from stresstest.world import openf1


def _fake_api(monkeypatch):
    t0 = "2026-03-28T06:00:00+00:00"
    laps = [  # driver, lap, duration, start offset s
        (1, 5, 89.00, 0), (1, 7, 88.80, 300), (16, 6, 89.50, 100),
        (44, 4, 91.00, 200), (63, 3, 90.40, 400), (63, 2, None, 500),
    ]
    from datetime import datetime, timedelta
    base = datetime.fromisoformat(t0)

    def iso(sec):
        return (base + timedelta(seconds=sec)).isoformat()

    lap_rows = [dict(driver_number=d, lap_number=n, lap_duration=dur,
                     date_start=iso(off)) for d, n, dur, off in laps]

    def loc(drv):
        rows = []
        for sec in np.arange(0.0, 700.0, 0.25):
            rows.append(dict(date=iso(sec), x=10 * drv + sec, y=-sec, z=1.0))
        return rows

    def fake_get(path, **params):
        if path == "sessions":
            return [dict(session_key=9999, circuit_short_name="Suzuka")]
        if path == "laps":
            return lap_rows
        if path == "location":
            return loc(params["driver_number"])
        raise AssertionError(path)

    monkeypatch.setattr(openf1, "_get", fake_get)


def test_fastest_lap_is_first_of_session_laps(monkeypatch):
    _fake_api(monkeypatch)
    f = openf1.load_fastest_lap_xy(2026, "Japan")
    s = openf1.load_session_laps_xy(2026, "Japan", within=1.02)
    assert (f.driver_number, f.lap_number) == (1, 7)
    assert (s[0].driver_number, s[0].lap_number) == (1, 7)
    assert np.array_equal(f.x, s[0].x) and np.array_equal(f.t_abs, s[0].t_abs)


def test_session_laps_one_per_driver_within_ratio(monkeypatch):
    _fake_api(monkeypatch)
    s = openf1.load_session_laps_xy(2026, "Japan", within=1.02)
    # best per driver: 1 -> 88.80, 16 -> 89.50, 63 -> 90.40, 44 -> 91.00 ; 1.02 x 88.80
    # = 90.576 keeps 1, 16, 63 (fastest first); 44 out; lap with no duration ignored
    assert [(t.driver_number, t.lap_duration) for t in s] == [(1, 88.8), (16, 89.5),
                                                               (63, 90.4)]
    for t in s:                                       # windowed to its own lap
        assert t.t_abs[-1] - t.t_abs[0] == pytest.approx(t.lap_duration, abs=0.25)

def test_pad_before_keeps_the_run_onto_the_line(monkeypatch):
    # decision 29d: pad_before_s extends the location window back before the lap
    # start; pad 0 is the v18 window; t_lap_start marks the line in both.
    _fake_api(monkeypatch)
    lap = openf1.load_fastest_lap_xy(2026, "Japan")
    pad = openf1.load_fastest_lap_xy(2026, "Japan", pad_before_s=10.0)
    assert lap.pad_before_s == 0.0 and pad.pad_before_s == 10.0
    assert lap.t_lap_start == pad.t_lap_start == pytest.approx(lap.t_abs[0])
    assert pad.t_abs[0] == pytest.approx(pad.t_lap_start - 10.0)
    assert pad.n_raw == lap.n_raw + 40                 # 10 s at 4 Hz
    np.testing.assert_array_equal(pad.x[-lap.n_raw:], lap.x)
    assert pad.lap_duration == lap.lap_duration