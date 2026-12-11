"""Circuit registry (world/circuits.py) and the OpenF1 circuit filter (openf1._session).

Pins:
1. Suzuka's session is the v18 one (2026 / Japan / Qualifying). Since v20 (decision
   33 (b)) it has no point q_d: it carries the trap bracket [0.4798, 0.9347].
2. No circuit has a point q_d: require_q_d refuses both (no solve without a world).
3. Folder layout (v20): every circuit one level down, every world one more.
4. The overwrite guard refuses any circuit writing outside its own subtree.
5. The OpenF1 lookup refuses a country matching two different circuits unless a
   circuit_short_name is given, and keeps the v18 first-session pick otherwise.
"""
from pathlib import Path

import pytest

from stresstest.world import openf1
from stresstest.world.circuits import (CIRCUITS, DEFAULT_CIRCUIT, check_results_dir,
                                       get_circuit, results_root)


def test_suzuka_entry_v20():
    c = get_circuit("suzuka")
    assert (c.year, c.country, c.session) == (2026, "Japan", "Qualifying")
    assert c.q_d is None and c.q_d_bracket == (0.4798, 0.9347)
    assert not c.legacy_paths and c.openf1_short is None
    with pytest.raises(ValueError, match="not fitted"):
        c.require_q_d()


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


def test_no_circuit_has_legacy_paths():
    assert [k for k, c in CIRCUITS.items() if c.legacy_paths] == []


def test_results_root_layout(tmp_path):
    assert results_root(tmp_path, get_circuit("suzuka")) == tmp_path / "suzuka"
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


def test_guard_constrains_suzuka_since_v20(tmp_path):
    s = get_circuit("suzuka")
    check_results_dir(tmp_path / "suzuka" / "fast" / "R26-x", tmp_path, s, "fast")
    for bad in (tmp_path / "R26-x",               # the v19 (legacy) folder
                tmp_path / "suzuka" / "slow" / "R26-x",
                Path("/elsewhere")):
        with pytest.raises(ValueError, match="outside"):
            check_results_dir(bad, tmp_path, s, "fast")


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
    assert c.grip_fixed == (1.657, 3.905)         # grip_circuit.py v20 run
    assert c.mu_scale_bracket == (0.9, 1.1)
    assert c.q_d_bracket == (0.3516, 0.6311)       # trap bracket, curve ii, q_l 3.905
    assert c.q_d is None                          # no point value: bracket only
    s = get_circuit("suzuka")
    assert s.grip_fixed is None and s.mu_scale_bracket is None   # live grip fit


def test_bracket_worlds_are_the_two_extremes():
    # decision 29g: fast = (q_lo, mu x high), slow = (q_hi, mu x low)
    from stresstest.world.circuits import bracket_world
    m = get_circuit("monza")
    assert bracket_world(m, "fast") == dict(name="fast", q_d=0.3516, mu_scale=1.1)
    assert bracket_world(m, "slow") == dict(name="slow", q_d=0.6311, mu_scale=0.9)
    with pytest.raises(ValueError, match="world must be"):
        bracket_world(m, None)
    s = get_circuit("suzuka")                     # v20: q_d only, no mu bracket
    assert bracket_world(s, "fast") == dict(name="fast", q_d=0.4798, mu_scale=1.0)
    assert bracket_world(s, "slow") == dict(name="slow", q_d=0.9347, mu_scale=1.0)
    with pytest.raises(ValueError, match="world must be"):
        bracket_world(s, None)


def test_world_folders_and_guard(tmp_path):
    m = get_circuit("monza")
    assert results_root(tmp_path, m, "fast") == tmp_path / "monza" / "fast"
    check_results_dir(tmp_path / "monza" / "fast" / "R26-x", tmp_path, m, "fast")
    with pytest.raises(ValueError, match="outside"):            # the other world
        check_results_dir(tmp_path / "monza" / "slow" / "R26-x", tmp_path, m, "fast")
    assert results_root(tmp_path, get_circuit("suzuka"), "fast") == tmp_path / "suzuka" / "fast"


def test_cap_grid_extends_on_the_same_step():
    # decision 29h: Monza extends to 120 m/s on the same step; decision 36: Suzuka
    # extends to 112.1429 m/s (451 points). Every point below 100 m/s is unchanged.
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    import numpy as np
    from collocate_gate1 import cap_grid
    g100 = cap_grid(100.0)
    np.testing.assert_array_equal(g100, np.linspace(5.0, 100.0, 400))
    gs = cap_grid(get_circuit("suzuka").v_grid_hi)
    assert len(gs) == 451 and abs(gs[-1] - 112.142857142857) < 1e-9
    assert gs[-1] >= 1.06 * 380.5 / 3.6 > gs[-2]        # first point >= 1.06 x G0 peak
    np.testing.assert_allclose(gs[:400], g100, rtol=0, atol=1e-12)
    g120 = cap_grid(get_circuit("monza").v_grid_hi)
    assert len(g120) == 484 and g120[-1] == 120.0
    np.testing.assert_allclose(g120[:400], g100, rtol=0, atol=1e-12)
    with pytest.raises(ValueError, match="step"):
        cap_grid(101.0)

def test_v20_suzuka_runs_in_worlds_like_monza():
    # the ladder and D-B drivers: Suzuka keeps its sets but needs a world, and its
    # folders / tags carry it; no world -> refused (never the v19 world-less folders)
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    import flatout_index as fi
    import ladder_w8 as lw
    import mesh_convergence as mc
    with pytest.raises(ValueError, match="world must be"):
        mc.results_dir("R26")
    lw.CIRCUIT, lw.WINDOW, lw.WORLD = "suzuka", 8, "slow"
    assert lw.suzuka_ctx()
    assert lw.ref_dir("r26").parts[-3:] == ("suzuka", "slow", lw.ref_dir("r26").name)
    assert lw.env_dir("r27").parent == mc.HERE.parent / "data" / "envelope" / "ladder_suzuka_W08" / "slow"
    assert lw.file_tag() == "suzuka_w08_slow"
    assert lw.load_published(None) == {}          # the world-less headline is not paired
    fi.CIRCUIT, fi.WORLD = "suzuka", "fast"
    assert fi.suzuka_ctx() and fi.tag() == "suzuka_fast"
    assert fi.ref_dir("r26").parts[-3:-1] == ("suzuka", "fast")

def test_melbourne_carries_the_suzuka_car_with_a_mu_bracket():
    from stresstest.world.circuits import bracket_world
    c = get_circuit("melbourne")
    s = get_circuit("suzuka")
    assert (c.year, c.country, c.session, c.openf1_short) == (2026, "Australia",
                                                               "Qualifying", None)
    assert c.q_d is None and not c.legacy_paths
    assert c.q_d_bracket == s.q_d_bracket                 # decision 76 (a)
    assert c.grip_fixed == (1.6574898795376316, 3.332071119105189)   # decision 77 (b)
    assert c.mu_scale_bracket == (0.9, 1.1)               # decision 78 (a)
    assert bracket_world(c, "fast") == dict(name="fast", q_d=0.4798, mu_scale=1.1)
    assert bracket_world(c, "slow") == dict(name="slow", q_d=0.9347, mu_scale=0.9)
    with pytest.raises(ValueError):
        bracket_world(c, None)