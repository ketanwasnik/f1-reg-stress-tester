"""Decision 91: C5.2.9 activity check kernel (C9-0, C9-lo, C9-hi, prediction P9).

Synthetic E(s) profiles on a 600-node lap (h = 6 m); W = 4 MJ as R26 C5.2.9. The
registered constants are pinned against their sources.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import soc_check_dc as sc  # noqa: E402

N, H, W = 600, 6.0, 4.0
S = np.arange(N + 1) * H


def _lap(E, deploy=None, harvest=0.0, lap=90.0):
    E = np.asarray(E, float)
    if deploy is None:
        deploy = W - E[-1] + harvest                      # ledger closes exactly
    return dict(s=S, E=E, deploy=deploy, harvest=harvest, lap=lap)


def _drain():
    """Full start, monotone drain to the floor at 80 % of the lap, flat after."""
    E = np.interp(np.arange(N + 1), [0, 0.8 * N, N], [W, 0.0, 0.0])
    return E


def test_registered_constants():
    import cap_check_circuit as cc
    assert sc.TAU_MJ == cc.HARV_TOL == 0.05
    assert sc.SET == "r26" and sc.PRED_LO is True
    assert sc.CIRCUITS == ("suzuka", "monza") and sc.WORLDS == ("fast", "slow")


def test_rules_r26_window_and_caps():
    for c in sc.CIRCUITS:
        W_, caps = sc.rules(c)
        assert W_ == 4.0 and caps == (8.5, 4.0)
    assert len(sc.cell_keys()) == 8


def test_c9_0_ledger_and_start():
    E = _drain()
    assert sc.c9_0(E, W, W - E[-1] + 1.0, 1.0)[0]
    assert not sc.c9_0(E, W, W - E[-1] + 1.0 + 0.06, 1.0)[0]      # ledger off by 0.06
    E2 = E.copy()
    E2[0] = W - 0.06                                              # start not full
    assert not sc.c9_0(E2, W, W - E2[-1], 0.0)[0]
    ok, g0, gl = sc.c9_0(E, W, W - E[-1] + 0.04, 0.0)            # inside tau
    assert ok and gl == pytest.approx(0.04)


def test_c9_lo_detects_floor_and_location():
    lo, k = sc.c9_lo(_drain())
    assert lo and S[k] == pytest.approx(0.8 * N * H)
    E = np.interp(np.arange(N + 1), [0, N], [W, 0.06])           # stops 0.06 above
    assert not sc.c9_lo(E)[0]
    E = np.interp(np.arange(N + 1), [0, N], [W, 0.05])           # exactly at tau
    assert sc.c9_lo(E)[0]


def test_c9_hi_ignores_full_start_and_finds_refill():
    assert sc.c9_hi(_drain(), W) == (False, None)                 # start never counts
    assert sc.c9_hi(np.full(N + 1, W), W) == (False, None)        # never left the top
    E = np.interp(np.arange(N + 1), [0, 100, 200, N], [W, 2.0, W, 0.0])
    hi, k = sc.c9_hi(E, W)
    assert hi and 100 < k <= 200
    E = np.interp(np.arange(N + 1), [0, 100, 200, N], [W, 2.0, W - 0.06, 0.0])
    assert not sc.c9_hi(E, W)[0]                                  # 0.06 short of the top
    E = np.interp(np.arange(N + 1), [0, 100, 200, N], [W, 2.0, W - 0.05, 0.0])
    assert sc.c9_hi(E, W) == (True, 200)                          # exactly at the band edge


def _cells(lo_all=True, drop=None, bad_ledger=None):
    cells = {}
    for i, key in enumerate(sc.cell_keys()):
        E = _drain()
        if not lo_all and i == 3:
            E = np.interp(np.arange(N + 1), [0, N], [W, 0.5])
        lap = _lap(E)
        if bad_ledger == i:
            lap["deploy"] += 0.2
        cells[key] = {"W": W, "best": None if drop == i else sc.judge_lap(lap, W)}
    return cells


def test_judge_prediction_pass_missed_not_judged():
    assert sc.judge(_cells()) == (True, [])
    v, r = sc.judge(_cells(lo_all=False))
    assert v is False and r == []
    v, r = sc.judge(_cells(drop=2))
    assert v is None and "no best-of lap" in r[0]
    v, r = sc.judge(_cells(bad_ledger=5))
    assert v is None and "C9-0 FAIL" in r[0]
    c = _cells()
    c.pop(next(iter(c)))
    v, r = sc.judge(c)
    assert v is None and "7 of 8 cells" in r[-1]


def test_judge_lap_fields():
    r = sc.judge_lap(_lap(_drain(), harvest=1.0), W)
    assert r["c0"] and r["lo"] and not r["hi"]
    assert r["e_end"] == pytest.approx(0.0) and r["s_refill"] is None
    assert r["deploy"] == pytest.approx(W + 1.0) and r["harvest"] == 1.0


def test_tag_wording():
    assert sc.tag(None) == "NOT JUDGED"
    assert sc.tag(True, True) == "PASS"
    assert sc.tag(False, True) == "PREDICTION MISSED"
    assert sc.tag(False) == "FAIL"