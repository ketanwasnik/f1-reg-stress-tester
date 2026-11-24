"""OpenF1 data ingest: lap position trace + car telemetry.

Network and disk I/O live here, out of the geometry kernel, so the kernel
stays unit-testable offline. Raw API responses are cached under
data/openf1_cache/ so a pulled session is reproducible and re-runs work
offline (Rule 26 spirit; data/ is gitignored).

OpenF1 position (x, y, z) comes from the same F1 position stream as FastF1,
in units of 1/10 m; this module scales to metres on the way out.

Both LapTrace and CarData carry t_abs (POSIX epoch seconds per sample, parsed
from the OpenF1 `date` field). This is the only key common to the two streams,
so it is what lets car_data (speed/throttle/brake) be aligned onto the lap's
arc-length axis (world/align.py); the gearing fit uses car_data alone and does
not need it, but the aero fit and the Gate-1 trace comparison do.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import requests

BASE = "https://api.openf1.org/v1"
POS_UNIT_TO_M = 0.1  # OpenF1 x/y/z are in 1/10 m


@dataclass(frozen=True)
class LapTrace:
    x: np.ndarray        # metres
    y: np.ndarray        # metres
    z: np.ndarray        # metres (elevation, from the same stream)
    t_abs: np.ndarray    # POSIX epoch seconds per location point (from `date`)
    year: int
    circuit: str
    session: str
    driver_number: int
    lap_number: int
    lap_duration: float
    session_key: int
    n_raw: int           # points returned inside the lap window
    t_lap_start: float = float("nan")   # POSIX epoch of the timed lap's start (line)
    pad_before_s: float = 0.0           # seconds of location kept BEFORE the line


@dataclass(frozen=True)
class CarData:
    speed: np.ndarray    # km/h
    rpm: np.ndarray
    n_gear: np.ndarray
    throttle: np.ndarray
    brake: np.ndarray
    drs: np.ndarray
    t_abs: np.ndarray    # POSIX epoch seconds per sample (from `date`)
    driver_number: int
    session_key: int


def _epoch(date_str):
    """POSIX seconds from an ISO 8601 `date`; NaN if missing/unparseable."""
    if not date_str:
        return np.nan
    try:
        return datetime.fromisoformat(date_str).timestamp()
    except ValueError:
        return np.nan


def _cache_dir() -> Path:
    d = Path("data") / "openf1_cache"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _get(path, **params):
    """GET an OpenF1 endpoint, caching the raw JSON to disk by path+params."""
    stem = path + "__" + "_".join(f"{k}-{v}" for k, v in sorted(params.items()))
    stem = "".join(c if (c.isalnum() or c in "-_") else "_" for c in stem)
    fp = _cache_dir() / f"{stem}.json"
    if fp.exists():
        return json.loads(fp.read_text(encoding="utf-8"))
    r = requests.get(f"{BASE}/{path}", params=params, timeout=60)
    r.raise_for_status()
    data = r.json()
    fp.write_text(json.dumps(data), encoding="utf-8")
    return data


def _session(year, country, session, circuit=None):
    """(session_key, circuit_short_name) of one session. circuit (OpenF1
    circuit_short_name) filters a country that holds two meetings; without it the
    first session is taken (v18 behaviour) unless the matches span two DIFFERENT
    circuits, which is refused rather than guessed (world/circuits.py)."""
    sessions = _get("sessions", year=year, country_name=country,
                    session_name=session)
    if not sessions:
        raise RuntimeError(f"OpenF1: no {year} {country} {session} session found")
    names = sorted({str(s.get("circuit_short_name")) for s in sessions})
    if circuit is not None:
        sessions = [s for s in sessions if s.get("circuit_short_name") == circuit]
        if not sessions:
            raise RuntimeError(f"OpenF1: no {year} {country} {session} session at "
                               f"{circuit!r}; circuits found: {names}")
    elif len(names) > 1:
        raise RuntimeError(f"OpenF1: {year} {country} {session} matches circuits "
                           f"{names}; give the circuit_short_name")
    sk = sessions[0]["session_key"]
    return sk, sessions[0].get("circuit_short_name", country)


def _timed_laps(sk):
    laps = _get("laps", session_key=sk)
    timed = [lp for lp in laps if lp.get("lap_duration") and lp.get("date_start")]
    if not timed:
        raise RuntimeError("OpenF1: no timed laps with a date_start")
    return timed


def _lap_trace(lap, sk, circuit, year, session, pad_before_s=0.0) -> LapTrace:
    """Window one driver's location stream to one timed lap (one source for both
    loaders). pad_before_s > 0 keeps that many seconds BEFORE the lap start too (the
    run onto the line from the previous lap, one continuous pass: decision 29d);
    t_lap_start marks the line either way."""
    drv = lap["driver_number"]
    loc = _get("location", session_key=sk, driver_number=drv)
    t_start = datetime.fromisoformat(lap["date_start"])
    t0 = t_start - timedelta(seconds=float(pad_before_s))
    t1 = t_start + timedelta(seconds=float(lap["lap_duration"]))
    pts = [
        d for d in loc
        if d.get("x") is not None and d.get("y") is not None
        and t0 <= datetime.fromisoformat(d["date"]) <= t1
    ]
    pts.sort(key=lambda d: d["date"])
    x = np.array([d["x"] for d in pts], float) * POS_UNIT_TO_M
    y = np.array([d["y"] for d in pts], float) * POS_UNIT_TO_M
    z = np.array([(d.get("z") or 0.0) for d in pts], float) * POS_UNIT_TO_M
    t_abs = np.array([_epoch(d.get("date")) for d in pts], float)
    return LapTrace(
        x=x, y=y, z=z, t_abs=t_abs, year=year, circuit=circuit, session=session,
        driver_number=drv, lap_number=int(lap["lap_number"]),
        lap_duration=float(lap["lap_duration"]), session_key=int(sk),
        n_raw=len(pts), t_lap_start=t_start.timestamp(),
        pad_before_s=float(pad_before_s),
    )


def load_fastest_lap_xy(year, country, session="Qualifying", circuit=None,
                        pad_before_s=0.0) -> LapTrace:
    """Fetch the fastest lap's (x, y, z) position trace, in metres.

    Picks the session's fastest timed lap, windows the driver's location
    stream to that lap, and returns a single-lap trace. t_abs carries each
    point's timestamp (epoch seconds) for cross-stream alignment. circuit: OpenF1
    circuit_short_name filter (see _session). pad_before_s: also keep that many
    seconds of location before the lap start (see _lap_trace); 0 = the lap only.
    """
    sk, name = _session(year, country, session, circuit)
    fast = min(_timed_laps(sk), key=lambda lp: lp["lap_duration"])
    return _lap_trace(fast, sk, name, year, session, pad_before_s)


def load_session_laps_xy(year, country, session="Qualifying", within=1.02, circuit=None):
    """Each driver's fastest timed lap of the session whose time is within `within`
    x the session's fastest, as LapTraces (fastest first). Same location windowing
    as load_fastest_lap_xy; for multi-lap geometry fusion (world/fusion.py)."""
    sk, name = _session(year, country, session, circuit)
    timed = _timed_laps(sk)
    best = {}
    for lp in timed:
        d = lp["driver_number"]
        if d not in best or lp["lap_duration"] < best[d]["lap_duration"]:
            best[d] = lp
    t_min = min(lp["lap_duration"] for lp in best.values())
    keep = sorted((lp for lp in best.values() if lp["lap_duration"] <= within * t_min),
                  key=lambda lp: lp["lap_duration"])
    return [_lap_trace(lp, sk, name, year, session) for lp in keep]


def load_car_data(year, country, session="Qualifying", driver_number=None,
                  circuit=None) -> CarData:
    """Fetch a driver's car_data (speed, rpm, n_gear, ...) for the whole session.

    Defaults to the fastest-lap driver. Cached like the location data. t_abs
    carries each sample's timestamp (epoch seconds) for cross-stream alignment.
    Same session lookup as the lap loaders (_session; circuit filter optional).
    """
    sk, _ = _session(year, country, session, circuit)
    if driver_number is None:
        laps = _get("laps", session_key=sk)
        timed = [lp for lp in laps if lp.get("lap_duration")]
        if not timed:
            raise RuntimeError("OpenF1: no timed laps to pick a driver")
        driver_number = min(timed, key=lambda lp: lp["lap_duration"])["driver_number"]
    cd = _get("car_data", session_key=sk, driver_number=driver_number)

    def col(key):
        return np.array([(d.get(key) if d.get(key) is not None else np.nan) for d in cd],
                        float)

    t_abs = np.array([_epoch(d.get("date")) for d in cd], float)
    return CarData(
        speed=col("speed"), rpm=col("rpm"), n_gear=col("n_gear"),
        throttle=col("throttle"), brake=col("brake"), drs=col("drs"),
        t_abs=t_abs, driver_number=int(driver_number), session_key=int(sk),
    )