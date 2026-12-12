"""Decision 80 (a): Melbourne ladder window named by containment of the measured run.

Synthetic lap L = 5239 m. Nominal build: W0 wraps (4900 -> 300), W1 300 -> 1500,
W2 1500 -> 2100, W3 2100 -> 3300 (holds the run 2149 -> 3232), W4 3300 -> 4900.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import windows_circuit as wc  # noqa: E402
from stresstest.hazard.windows import HazardWindow  # noqa: E402

L = 5239.0


def _w(i, a, b, nodes, wraps=False):
    return HazardWindow(i, float(a), float(b), float((b - a) % L), 1.0, 1.0,
                        np.asarray(nodes), wraps)


def _nominal():
    return [_w(0, 4900, 300, [0], True), _w(1, 300, 1500, [1]), _w(2, 1500, 2100, [2]),
            _w(3, 2100, 3300, np.arange(30, 40)), _w(4, 3300, 4900, [4])]


SENS = {0: 9.0, 1: 0.1, 2: 5.0, 3: 0.4, 4: 0.0}


def test_registered_constants():
    assert wc.MEL_RUN_M == (2149.0, 3232.0)
    assert wc.MEL_N_WIN_BAND == (5, 10)
    assert wc.MEL_LABEL == "grip not validated at Melbourne"


def test_all_pass_names_the_window_by_containment():
    nom = _nominal()
    j = wc.judge_melbourne({1.0: nom, 0.9: list(nom), 1.1: list(nom)}, SENS, L)
    assert j["ladder"] == 3 and j["lw"] and j["m0"] and j["m2"] and j["m3"]
    assert j["m4"] is True and j["mc"] is True and j["mc_kmh"] == 0.4


def test_index_shift_elsewhere_keeps_the_name():
    nom = _nominal()
    shifted = [_w(0, 4900, 300, [0], True), _w(1, 300, 900, [1]), _w(2, 900, 1500, [9])] + \
        [_w(i + 1, w.apex_in, w.apex_out, w.nodes) for w in nom[2:] for i in [w.index]]
    j = wc.judge_melbourne({1.0: nom, 0.9: shifted, 1.1: list(nom)}, SENS, L)
    assert j["ladder"] == 3 and j["lw"] and j["m4"] is True
    assert j["m3"] is False                       # a split elsewhere: M3 only


def test_kink_split_at_0p9_fails_lw_and_m4():
    nom = _nominal()
    split = nom[:3] + [_w(3, 2100, 2760, np.arange(30, 35)),
                       _w(4, 2760, 3300, np.arange(35, 40)), _w(5, 3300, 4900, [4])]
    j = wc.judge_melbourne({1.0: nom, 0.9: split, 1.1: list(nom)}, SENS, L)
    assert j["ladder"] == 3                       # named on the nominal build
    assert j["lw"] is False and j["m4"] is False
    assert j["hold"][0.9] == []


def test_no_ladder_window_leaves_m4_mc_not_judged():
    nom = _nominal()
    split = nom[:3] + [_w(3, 2100, 2760, [30]), _w(4, 2760, 3300, [31]),
                       _w(5, 3300, 4900, [4])]
    j = wc.judge_melbourne({1.0: split}, {i: 0.0 for i in range(6)}, L)
    assert j["ladder"] is None and j["lw"] is False
    assert j["m4"] is None and j["mc"] is None
    assert wc.judged(None) == "NOT JUDGED" and wc.judged(None, True) == "NOT JUDGED"


def test_mc_uses_the_ladder_window_sensitivity():
    nom = _nominal()
    j = wc.judge_melbourne({1.0: nom}, {**SENS, 3: 1.21}, L)
    assert j["mc"] is False
    j = wc.judge_melbourne({1.0: nom}, {**SENS, 3: 1.2}, L)
    assert j["mc"] is True


def test_m0_band_and_m2_wrap():
    nom = _nominal()[:4]                          # 4 windows: below the band
    j = wc.judge_melbourne({1.0: nom}, SENS, L)
    assert j["m0"] is False
    no_wrap = [_w(0, 0, 300, [0])] + _nominal()[1:]
    assert wc.judge_melbourne({1.0: no_wrap}, SENS, L)["m2"] is False


def test_run_must_be_inside_not_overlapping():
    nom = [_w(0, 4900, 300, [0], True), _w(1, 300, 2200, [1]), _w(2, 2200, 4900, [2])]
    j = wc.judge_melbourne({1.0: nom}, {0: 0, 1: 0, 2: 0}, L)
    assert j["hold"][1.0] == [] and j["ladder"] is None