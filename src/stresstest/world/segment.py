"""Structural segmentation of a lap into corners and straights.

Pure kernel on (s, kappa): no I/O, no plotting. A corner is a connected run
where |kappa| exceeds a cutoff 1/R_c; a straight is a connected low-curvature
run at least min_straight long. These segments are the scaffold onto which the
published zones and lines are anchored (Straight-Mode / Activation Zones,
Detection / Activation / Control lines) in the ingest + plot layer.

The lap is periodic: the start/finish line sits mid-straight, so a single
flying lap splits the main straight across s=0. With periodic=True the lap is
cut at the sharpest corner (guaranteed mid-corner, so no straight is split by
the seam), segmented, and mapped back; a segment crossing s=0 is returned with
wraps=True and its full length. r_corner and min_straight are the exposed knobs
(Rule 24).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Segment:
    kind: str          # "corner" or "straight"
    s0: float          # start arc length, m (may exceed s1 if the segment wraps s=0)
    s1: float          # end arc length, m
    length: float      # true length, m (correct even when wrapping)
    apex_s: float      # s of |kappa| max (corner) or midpoint (straight), m
    apex_kappa: float  # signed kappa there, 1/m
    wraps: bool = False  # True if the segment crosses s=0


def segment_track(s, kappa, r_corner=200.0, min_straight=150.0, periodic=True):
    """Segment a lap into corners and straights from signed curvature.

    A sample is cornering where |kappa| > 1/r_corner. Connected cornering runs
    are corners (apex = |kappa| max); connected non-cornering runs at least
    min_straight long are straights. Returns a list of Segment ordered by apex_s.
    """
    s = np.asarray(s, float)
    kappa = np.asarray(kappa, float)
    n = len(s)
    kappa_c = 1.0 / r_corner
    L = s[-1] - s[0]

    start = int(np.argmax(np.abs(kappa))) if periodic else 0
    kap = kappa[np.r_[np.arange(start, n), np.arange(0, start)]]
    seam = float(np.median(np.diff(s)))
    sr = np.empty(n)
    sr[:n - start] = s[start:] - s[start]
    sr[n - start:] = (s[-1] - s[start]) + seam + (s[:start] - s[0])

    cornering = np.abs(kap) > kappa_c
    runs = []
    i = 0
    while i < n:
        j = i
        while j + 1 < n and cornering[j + 1] == cornering[i]:
            j += 1
        runs.append([bool(cornering[i]), i, j])
        i = j + 1
    # merge the two halves of the corner the seam cut through (first & last run)
    if periodic and len(runs) > 1 and runs[0][0] == runs[-1][0]:
        runs[0][1] = runs[-1][1] - n   # negative index marks the wrapped-back half
        runs.pop()

    if periodic:
        def to_orig(v):
            return (v + (s[start] - s[0])) % L + s[0]
    else:
        def to_orig(v):
            return v + s[0]

    segs = []
    for cornering_run, i, j in runs:
        wrapped = i < 0
        ii = i % n
        if cornering_run:
            rng = (np.r_[np.arange(ii, n), np.arange(0, j + 1)]
                   if wrapped else np.arange(i, j + 1))
            k = rng[int(np.argmax(np.abs(kap[rng])))]
            apex_sr, apex_k = float(sr[k]), float(kap[k])
            length = (sr[j] - sr[ii] + L) if wrapped else (sr[j] - sr[i])
            s0r, s1r = float(sr[ii]), float(sr[j])
        else:
            length = sr[j] - sr[i]
            if length < min_straight:
                continue
            mid = (i + j) // 2
            apex_sr, apex_k = float(sr[mid]), float(kap[mid])
            s0r, s1r = float(sr[i]), float(sr[j])
        o0, o1, oa = to_orig(s0r), to_orig(s1r), to_orig(apex_sr)
        segs.append(Segment("corner" if cornering_run else "straight",
                            o0, o1, float(length), oa, apex_k, bool(o1 < o0)))
    segs.sort(key=lambda sg: sg.apex_s)
    return segs