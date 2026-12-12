"""Decision 85: Gate 2b criterion kernel (sections, G2b-1, G2b-R, verdict, context).

Synthetic periodic lap: N = 600 nodes, h = 6 m, L = 3600 m, run arc scaled into it
where needed; the registered constants are pinned against their sources.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import gate2b_melbourne as g  # noqa: E402
from stresstest.hazard import flatout as fo  # noqa: E402

S, L_, P, F, B, G = fo.SUPER, fo.LIFT, fo.PART, fo.FLAT, fo.BRAKE, fo.GRIP
N, H = 600, 6.0
L = N * H
s = np.arange(N) * H


def _codes(runs, base=F):
    c = np.full(N, base, int)
    for a, b, k in runs:                       # node ranges [a, b)
        c[a:b] = k
    return c


def test_registered_constants():
    import flatout_index as fi
    import windows_circuit as wc
    assert g.GAP_NODES == fi.N_RAMP == 2
    assert g.RUN_M == wc.MEL_RUN_M == (2149.0, 3232.0)
    assert g.DECAY_M == (2619.0, 3232.0) and g.FRAC_MIN == 0.5
    assert g.MEMBER == (S, L_) and g.BRIDGE == (P, F)
    assert [m[3] for m in g.MEASURED] == [0, 7, 0, 52, 9, 0, 0]
    assert g.MEASURED[3][1:3] == (2754.0, 3232.0) and g.MEASURED[6][1:3] == (4827.0, 302.0)
    assert g.WORLDS == ("fast", "slow") and g.PRED_PASS is True
    assert g.MEL_LABEL == "grip not validated at Melbourne"


def test_sections_bridge_rules():
    c = _codes([(100, 110, S), (110, 112, P), (112, 120, L_)])      # 2-node PART gap
    assert [len(x) for x in g.sections(c)] == [20]
    c = _codes([(100, 110, S), (110, 113, P), (113, 120, S)])      # 3-node gap: split
    assert [len(x) for x in g.sections(c)] == [10, 7]
    c = _codes([(100, 110, S), (110, 111, B), (111, 120, S)])      # BRAKE never bridged
    assert [len(x) for x in g.sections(c)] == [10, 9]
    c = _codes([(100, 110, S), (110, 111, G), (111, 120, S)])      # GRIP never bridged
    assert len(g.sections(c)) == 2
    assert g.sections(_codes([])) == []
    assert len(g.sections(np.full(N, S))) == 1


def test_sections_wrap_is_one():
    c = _codes([(590, 600, S), (0, 5, L_)])
    secs = g.sections(c)
    assert len(secs) == 1 and len(secs[0]) == 15 and secs[0][0] == 590


def test_g2b1_location():
    arc = (1200.0, 1800.0)                     # nodes 200..300
    c = _codes([(210, 260, S), (400, 420, L_)])           # largest inside
    r = g.g2b1(c, s, L, arc)
    assert r["ok"] and r["frac"] == 1.0 and r["length"] == 300.0 and r["n_sec"] == 2
    c = _codes([(210, 230, S), (400, 460, L_)])           # largest outside
    assert not g.g2b1(c, s, L, arc)["ok"]
    c = _codes([(250, 350, S)])                            # straddles: 51/100 inside
    r = g.g2b1(c, s, L, arc)
    assert r["frac"] == pytest.approx(0.51) and r["ok"]
    c = _codes([(252, 352, S)])                            # 49/100 inside
    assert not g.g2b1(c, s, L, arc)["ok"]
    r = g.g2b1(_codes([]), s, L, arc)
    assert not r["ok"] and r["n_sec"] == 0


def test_part_alone_is_not_a_section():
    c = _codes([(210, 260, P)])
    assert g.sections(c) == [] and not g.g2b1(c, s, L, (1200.0, 1800.0))["ok"]


def test_coverage_and_per_straight():
    c = _codes([(100, 150, S), (150, 160, L_), (160, 170, P)])
    assert g.coverage(c, s, L, (600.0, 894.0), g.MEMBER) == 1.0      # nodes 100-149
    assert g.coverage(c, s, L, (600.0, 960.0), g.MEMBER) == pytest.approx(60 / 61)
    assert g.coverage(c, s, L, (600.0, 960.0), (P,)) == pytest.approx(1 / 61)
    ss = np.arange(900) * 6.0
    c2 = np.full(900, F)
    c2[(ss >= 2754) & (ss <= 3232)] = S
    ps = g.per_straight(c2, ss, 5400.0)
    assert ps[4][0] == pytest.approx(np.sum((ss >= 2754) & (ss <= 3232)) * 6.0)
    assert ps[4][3] == 52.0 and ps[1][0] == 0.0


def _w(complete=True, binding=True, ok1=True, ok2=True, n=2):
    good, bad = _codes([(210, 260, S)]), _codes([(400, 460, S)])
    arc_codes = [good if ok1 else bad, good if ok2 else bad]
    return dict(complete=complete, binding=binding,
                laps=[(f"k{i}", arc_codes[i], s, L) for i in range(n)])


@pytest.fixture
def arc(monkeypatch):
    monkeypatch.setattr(g, "RUN_M", (1200.0, 1800.0))
    monkeypatch.setattr(g.g2b1, "__defaults__", ((1200.0, 1800.0), g.FRAC_MIN, g.GAP_NODES))


def test_judge_pass(arc):
    j = g.judge({"fast": _w(), "slow": _w()})
    assert j["verdict"] is True and j["rows"]["fast"]["best"] == "k0"


def test_judge_second_best_fails(arc):
    j = g.judge({"fast": _w(), "slow": _w(ok2=False)})
    assert j["verdict"] is False and j["rows"]["slow"]["g1"] and not j["rows"]["slow"]["gr"]


def test_judge_best_fails(arc):
    assert g.judge({"fast": _w(ok1=False), "slow": _w()})["verdict"] is False


@pytest.mark.parametrize("kw, why", [(dict(complete=False), "eight starts"),
                                     (dict(binding=False), "not binding"),
                                     (dict(n=1), "fewer than two")])
def test_judge_not_judged(arc, kw, why):
    j = g.judge({"fast": _w(**kw), "slow": _w()})
    assert j["verdict"] is None and any(why in r for r in j["reasons"])


def test_judge_needs_both_worlds(arc):
    assert g.judge({"fast": _w()})["verdict"] is None


def test_tag():
    assert g.tag(None) == "NOT JUDGED" and g.tag(True) == "PASS"
    assert g.tag(False) == "FAIL" and g.tag(False, True) == "PREDICTION MISSED"