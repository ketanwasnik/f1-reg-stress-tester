"""Circuit registry (world/circuits.py) and the OpenF1 circuit filter (openf1._session).

Pins:
1. Suzuka's entry reproduces the v18 hard-wired values (2026 / Japan / Qualifying,
   q_d 0.73), so every Suzuka result stands.
2. Monza is registered unfitted: require_q_d refuses (no solve without a fitted drag).
3. Folder layout: Suzuka keeps the v18 root, any other circuit one level down.
4. The overwrite guard refuses a non-legacy circuit writing outside its subtree,
   including into Suzuka's folders; Suzuka itself is unconstrained.
5. The OpenF1 lookup refuses a country matching two different circuits unless a
   circuit_short_name is given, and keeps the v18 first-session pick otherwise.
"""
from pathlib import Path

import pytest

from stresstest.world import openf1
from stresstest.world.circuits import (CIRCUITS, DEFAULT_CIRCUIT, check_results_dir,
                                       get_circuit, results_root)


def test_suzuka_entry_is_the_v18_constants():
    c = get_circuit("suzuka")
    assert (c.year, c.country, c.session) == (2026, "Japan", "Qualifying")
    assert c.q_d == 0.73 and c.require_q_d() == 0.73
    assert c.legacy_paths and c.openf1_short is None


def test_default_is_suzuka_and_lookup_is_case_insensitive():
    assert DEFAULT_CIRCUIT == "suzuka"
    assert get_circuit(None) is CIRCUITS["suzuka"]
    assert get_circuit("MONZA") is CIRCUITS["monza"]
    with pytest.raises(KeyError):
        get_circuit("imola")


def test_monza_unfitted_refuses_a_solve():
    c = get_circuit("monza")
    assert (c.year, c.country, c.session) == (2026, "Italy", "Qualifying")
    assert c.q_d is None and not c.legacy_paths
    with pytest.raises(ValueError, match="not fitted"):
        c.require_q_d()


def test_only_suzuka_has_legacy_paths():
    assert [k for k, c in CIRCUITS.items() if c.legacy_paths] == ["suzuka"]


def test_results_root_layout(tmp_path):
    assert results_root(tmp_path, get_circuit("suzuka")) == tmp_path
    assert results_root(tmp_path, get_circuit("monza")) == tmp_path / "monza"


def test_guard_refuses_monza_outside_its_subtree(tmp_path):
    monza = get_circuit("monza")
    check_results_dir(tmp_path / "monza" / "R26-x", tmp_path, monza)      # own: ok
    check_results_dir(tmp_path / "monza", tmp_path, monza)                # root: ok
    for bad in (tmp_path / "R26-x",               # Suzuka's (legacy) folder
                tmp_path,                         # the shared root
                tmp_path / "monzaX" / "R26-x"):   # prefix look-alike
        with pytest.raises(ValueError, match="outside"):
            check_results_dir(bad, tmp_path, monza)


def test_guard_leaves_suzuka_unconstrained(tmp_path):
    check_results_dir(tmp_path / "R26-x", tmp_path, get_circuit("suzuka"))
    check_results_dir(Path("/elsewhere"), tmp_path, get_circuit("suzuka"))


def _sessions(monkeypatch, rows):
    def fake_get(path, **params):
        assert path == "sessions"
        return rows
    monkeypatch.setattr(openf1, "_get", fake_get)


def test_session_two_circuits_refused_without_filter(monkeypatch):
    _sessions(monkeypatch, [dict(session_key=1, circuit_short_name="Catalunya"),
                            dict(session_key=2, circuit_short_name="Madring")])
    with pytest.raises(RuntimeError, match="matches circuits"):
        openf1._session(2026, "Spain", "Qualifying")
    assert openf1._session(2026, "Spain", "Qualifying", "Madring") == (2, "Madring")


def test_session_filter_miss_lists_circuits(monkeypatch):
    _sessions(monkeypatch, [dict(session_key=7, circuit_short_name="Monza")])
    with pytest.raises(RuntimeError, match="circuits found"):
        openf1._session(2026, "Italy", "Qualifying", "Imola")


def test_session_single_circuit_keeps_first_pick(monkeypatch):
    # v18 behaviour: several rows of ONE circuit -> the first session, no error
    _sessions(monkeypatch, [dict(session_key=5, circuit_short_name="Suzuka"),
                            dict(session_key=6, circuit_short_name="Suzuka")])
    assert openf1._session(2026, "Japan", "Qualifying") == (5, "Suzuka")


def test_monza_world_brackets_registered():
    # decisions 29c-29f / 29e: one source for Monza's world inputs
    c = get_circuit("monza")
    assert c.grip_fixed == (1.657, 3.895)
    assert c.mu_scale_bracket == (0.9, 1.1)
    assert c.q_d_bracket == (0.3518, 0.4163)
    assert c.q_d is None                          # no point value: bracket only
    s = get_circuit("suzuka")
    assert s.grip_fixed is None and s.mu_scale_bracket is None and s.q_d_bracket is None


def test_bracket_worlds_are_the_two_extremes():
    # decision 29g: fast = (q_lo, mu x high), slow = (q_hi, mu x low)
    from stresstest.world.circuits import bracket_world
    m = get_circuit("monza")
    assert bracket_world(m, "fast") == dict(name="fast", q_d=0.3518, mu_scale=1.1)
    assert bracket_world(m, "slow") == dict(name="slow", q_d=0.4163, mu_scale=0.9)
    with pytest.raises(ValueError, match="world must be"):
        bracket_world(m, None)
    s = get_circuit("suzuka")
    assert bracket_world(s) == dict(name="nominal", q_d=0.73, mu_scale=1.0)
    with pytest.raises(ValueError, match="no bracket worlds"):
        bracket_world(s, "fast")


def test_world_folders_and_guard(tmp_path):
    m = get_circuit("monza")
    assert results_root(tmp_path, m, "fast") == tmp_path / "monza" / "fast"
    check_results_dir(tmp_path / "monza" / "fast" / "R26-x", tmp_path, m, "fast")
    with pytest.raises(ValueError, match="outside"):            # the other world
        check_results_dir(tmp_path / "monza" / "slow" / "R26-x", tmp_path, m, "fast")
    with pytest.raises(ValueError, match="no world folders"):
        results_root(tmp_path, get_circuit("suzuka"), "fast")


def test_cap_grid_extends_on_the_same_step():
    # decision 29h: Suzuka keeps the committed grid exactly; Monza extends to 120 m/s
    # on the same step, so every point below 100 m/s is unchanged
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    import numpy as np
    from collocate_gate1 import cap_grid
    g100 = cap_grid(get_circuit("suzuka").v_grid_hi)
    np.testing.assert_array_equal(g100, np.linspace(5.0, 100.0, 400))
    g120 = cap_grid(get_circuit("monza").v_grid_hi)
    assert len(g120) == 484 and g120[-1] == 120.0
    np.testing.assert_allclose(g120[:400], g100, rtol=0, atol=1e-12)
    with pytest.raises(ValueError, match="step"):
        cap_grid(101.0)