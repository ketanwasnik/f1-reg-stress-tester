"""Per-circuit C5.2.10 caps.

Suzuka and Monza keep the rulebook key sweep exactly (8.5, 4 MJ under R26 and R27,
the values every v20 result and the frozen forecast rest on). Melbourne gets its own
7 MJ (PUBLIC), checked inside [quali_floor_ii, base] of the loaded rulebook, and runs
R26 only (decision 75 (a)).
"""
import dataclasses
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import collocate_gate1 as cg  # noqa: E402
import flatout_index as fi  # noqa: E402
import ladder_w8 as lw  # noqa: E402
from stresstest.rulebook.loader import load_rulebook  # noqa: E402
from stresstest.world import circuits as wc  # noqa: E402

V20_CAPS = (8.5, 4.0)


@pytest.mark.parametrize("stem", ["r26", "r27"])
@pytest.mark.parametrize("circuit", [None, "suzuka", "monza"])
def test_suzuka_monza_keep_the_key_sweep(stem, circuit):
    rb = load_rulebook(stem)
    assert cg.energy_rules(rb, circuit) == cg.energy_rules(rb)
    assert cg.energy_rules(rb, circuit)["recharge_caps"] == V20_CAPS


def test_registry_defaults_leave_suzuka_monza_unset():
    for k in ("suzuka", "monza"):
        c = wc.get_circuit(k)
        assert c.recharge_caps_mj is None and c.rule_versions is None


def test_melbourne_gets_7_mj_under_r26():
    r = cg.energy_rules(load_rulebook("r26"), "melbourne")
    assert r["recharge_caps"] == (7.0,)
    assert r["version"] == "R26"
    # the other energy values are the rulebook's, untouched by the circuit
    base = cg.energy_rules(load_rulebook("r26"))
    assert (r["ers_cap"], r["soc_window"]) == (base["ers_cap"], base["soc_window"])


def test_melbourne_refuses_r27():
    with pytest.raises(ValueError, match="not allowed"):
        cg.energy_rules(load_rulebook("r27"), "melbourne")


@pytest.mark.parametrize("bad", [(3.9,), (8.6,), (7.0, 9.0), ()])
def test_caps_outside_the_c5_2_10_range_refused(monkeypatch, bad):
    mel = dataclasses.replace(wc.get_circuit("melbourne"), recharge_caps_mj=bad)
    monkeypatch.setitem(wc.CIRCUITS, "melbourne", mel)
    with pytest.raises(ValueError, match="outside"):
        cg.energy_rules(load_rulebook("r26"), "melbourne")


@pytest.mark.parametrize("edge", [(4.0,), (8.5,)])
def test_range_edges_accepted(monkeypatch, edge):
    mel = dataclasses.replace(wc.get_circuit("melbourne"), recharge_caps_mj=edge)
    monkeypatch.setitem(wc.CIRCUITS, "melbourne", mel)
    assert cg.energy_rules(load_rulebook("r26"), "melbourne")["recharge_caps"] == edge


@pytest.mark.parametrize("circuit, want", [("suzuka", V20_CAPS), ("monza", V20_CAPS),
                                           ("melbourne", (7.0,))])
def test_drivers_read_the_circuit_caps(monkeypatch, circuit, want):
    monkeypatch.setattr(fi, "CIRCUIT", circuit)
    assert fi.caps() == want
    assert fi.CAPS == V20_CAPS
    monkeypatch.setattr(lw, "CIRCUIT", circuit)
    assert lw.caps_of("r26") == want