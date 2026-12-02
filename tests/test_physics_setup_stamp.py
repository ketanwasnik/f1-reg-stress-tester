"""Setup stamp + guard (stresstest.physics.setup_stamp) and the script loaders that use it.

Pins:
1. A stamp made under the current code passes for every rule version the T2 runs use.
2. A v19 lap (no stamp) and every single-field change of a stamp are refused:
   the withdrawn A2 deploy key, the old 44 kg mass (770 kg quali), an unknown rulebook.
3. The stamp survives an .npz round trip (0-d arrays), so a saved lap is read as saved.
4. Every script loader / planner refuses a stale file instead of counting it as done:
   mesh_convergence (stamped_exists, _load, load_best), ladder_w8._npz,
   flatout_index._load, envelope_run._load, envelope_mesh_bias._npz.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

from stresstest.physics.mass import min_mass
from stresstest.physics.setup_stamp import (CHECKED_KEYS, StaleLapError, check_stamp,
                                            expected_deploy_key, expected_mass_kg,
                                            make_stamp, stamp_problem)
from stresstest.rulebook.loader import load_rulebook
from stresstest.rulebook.session import quali_deploy_key

VERSIONS = ("r26", "r26_l_fuel", "r26_l_soc", "r26_l_ers", "r26_l_deploy",
            "r27", "r27_a1", "r27_a5", "r27_a7")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))


def _stamp(version="r26", m=None):
    return make_stamp(load_rulebook(version), min_mass("qualifying") if m is None else m,
                      q_d=0.73, mu=1.657, q_l=3.323)


# --- the kernel ------------------------------------------------------------------

@pytest.mark.parametrize("version", VERSIONS)
def test_current_stamp_passes(version):
    s = _stamp(version)
    assert stamp_problem(s) is None
    check_stamp(s, "x")                                   # no raise


@pytest.mark.parametrize("version", VERSIONS)
def test_rule_name_maps_back_to_its_file(version):
    rb = load_rulebook(version)
    assert expected_deploy_key(rb.name) == quali_deploy_key(rb)


def test_r26_stamp_values():
    s = _stamp("r26")
    assert s["stamp_rules"] == "R26"
    assert s["quali_deploy_key"] == "overtake_active"
    assert s["mass_kg"] == pytest.approx(772.0)
    assert expected_mass_kg() == pytest.approx(772.0)


def test_missing_stamp_refused():
    p = stamp_problem({"failed": False, "lap": 92.0})
    assert p is not None and "no setup stamp" in p
    for k in CHECKED_KEYS:                                # each field alone is required
        s = _stamp()
        del s[k]
        assert "no setup stamp" in stamp_problem(s)


def test_withdrawn_a2_key_refused():
    s = _stamp("r26")
    s["quali_deploy_key"] = "overtake_inactive"           # the v19 R26 reading
    assert "quali deploy" in stamp_problem(s)


def test_old_mass_refused():
    s = _stamp("r26", m=770.0)                            # 726 + 44, the v19 car
    assert "mass" in stamp_problem(s)


def test_unknown_rulebook_refused():
    s = _stamp()
    s["stamp_rules"] = "R99"
    assert "not in this code" in stamp_problem(s)


def test_check_raises_stale_error_naming_the_file():
    with pytest.raises(StaleLapError, match="ds6_r8.5_base.npz"):
        check_stamp({}, "ds6_r8.5_base.npz")
    assert issubclass(StaleLapError, ValueError)


def test_npz_round_trip(tmp_path):
    f = tmp_path / "lap.npz"
    np.savez(f, failed=False, lap=92.0, **_stamp("r27"))
    d = dict(np.load(f, allow_pickle=False))
    assert stamp_problem(d) is None


# --- the script loaders ----------------------------------------------------------

def _save(f, stamped, **extra):
    f.parent.mkdir(parents=True, exist_ok=True)
    fields = dict(failed=False, success=True, lap=92.0, eps_final=0.18, h=6.0,
                  model_form="c5221inv", **extra)
    if stamped:
        fields.update(_stamp())
    np.savez(f, **fields)


def test_mesh_convergence_stamped_exists(tmp_path):
    import mesh_convergence as mc
    assert mc.stamped_exists(tmp_path / "none.npz") is False
    _save(tmp_path / "new.npz", stamped=True)
    assert mc.stamped_exists(tmp_path / "new.npz") is True
    _save(tmp_path / "old.npz", stamped=False)
    with pytest.raises(StaleLapError):
        mc.stamped_exists(tmp_path / "old.npz")


def test_mesh_convergence_failed_stale_file_refused(tmp_path):
    # a v19 FAILED file must not read as "attempted" either
    import mesh_convergence as mc
    np.savez(tmp_path / "f.npz", failed=True, wall_s=1.0, h=6.0, msg="x")
    with pytest.raises(StaleLapError):
        mc.stamped_exists(tmp_path / "f.npz")


def test_mesh_convergence_load_and_load_best(tmp_path, monkeypatch):
    import mesh_convergence as mc
    monkeypatch.setattr(mc, "OUT", tmp_path)
    _save(mc._fname(6.0, 8.5, "base"), stamped=True)
    assert mc._load(6.0, 8.5, "base")["lap"] == pytest.approx(92.0)
    d, start = mc.load_best(tmp_path, 6.0, 8.5)
    assert start == "base"
    _save(mc._fname(6.0, 8.5, "pert"), stamped=False)
    with pytest.raises(StaleLapError):
        mc._load(6.0, 8.5, "pert")
    with pytest.raises(StaleLapError):
        mc.load_best(tmp_path, 6.0, 8.5)


def test_ladder_flatout_envelope_loaders(tmp_path, monkeypatch):
    import envelope_mesh_bias as emb
    import envelope_run as er
    import flatout_index as fi
    import ladder_w8 as lw
    good, bad = tmp_path / "good.npz", tmp_path / "bad.npz"
    _save(good, stamped=True)
    _save(bad, stamped=False)
    for load in (lw._npz, fi._load, emb._npz):
        assert load(tmp_path / "none.npz") is None
        assert load(good)["lap"] == pytest.approx(92.0)
        with pytest.raises(StaleLapError):
            load(bad)
    # envelope_run._load resolves its own file name under er.OUT: redirect OUT to
    # tmp_path first, so no file under data/ is ever written or touched
    monkeypatch.setattr(er, "OUT", tmp_path / "env")
    _save(er._fname(8, "max", 8.5, "d2"), stamped=False)
    with pytest.raises(StaleLapError):
        er._load(8, "max", 8.5, "d2")
    _save(er._fname(8, "max", 8.5, "d3"), stamped=True)
    assert er._load(8, "max", 8.5, "d3")["lap"] == pytest.approx(92.0)


# --- the save path: mesh_convergence.solve_one writes the stamp --------------------

def _fake_ctx():
    from types import SimpleNamespace
    L = 600.0
    s_raw = np.linspace(0.0, L, 101)
    world = dict(lap_length=L, s_raw=s_raw, kappa_on_raw=np.zeros_like(s_raw),
                 theta_raw=np.zeros_like(s_raw))
    res = SimpleNamespace(s=s_raw, v=np.full_like(s_raw, 60.0),
                          deploy_kw=np.zeros_like(s_raw))
    return dict(world=world, m=772.0, grip=SimpleNamespace(mu=1.657, q_l=3.323), res=res,
                q_d=0.73, soc=4.0, ers=350.0,
                tables=dict(v_grid=np.linspace(5.0, 100.0, 400)),   # as setup builds it
                stamp=_stamp("r26"))


def _fake_result(s):
    from types import SimpleNamespace
    z = np.zeros_like(s)
    zm = np.zeros(len(s) - 1)
    return SimpleNamespace(s=s, v=z + 60.0, E=z, p_k=z, lap_time_s=10.0, f_x=z,
                           p_km=zm, f_xm=zm, p_ice=z, reg_penalty=0.0, j_reg=10.0,
                           deploy_mj=0.0, harvest_mj=0.0, recharge_shadow_s_per_mj=0.0,
                           eps_final=0.18, iters=1, success=True, return_status="ok",
                           constr_viol=0.0, inf_du=0.0)


def test_solve_one_saves_the_stamp(tmp_path, monkeypatch):
    import mesh_convergence as mc
    from stresstest.physics import collocation as co
    monkeypatch.setattr(mc, "OUT", tmp_path)
    monkeypatch.setattr(co, "solve_collocation",
                        lambda s, *a, **k: _fake_result(s))
    mc.solve_one(_fake_ctx(), 6.0, 8.5, "base")
    d = dict(np.load(mc._fname(6.0, 8.5, "base"), allow_pickle=False))
    assert stamp_problem(d) is None
    assert str(d["quali_deploy_key"]) == "overtake_active"
    assert float(d["stamp_q_d"]) == pytest.approx(0.73)
    assert mc.stamped_exists(mc._fname(6.0, 8.5, "base"))


def test_solve_one_failed_save_is_stamped(tmp_path, monkeypatch):
    import mesh_convergence as mc
    from stresstest.physics import collocation as co

    def boom(*a, **k):
        raise RuntimeError("return_status is 'Maximum_Iterations_Exceeded'")
    monkeypatch.setattr(mc, "OUT", tmp_path)
    monkeypatch.setattr(co, "solve_collocation", boom)
    mc.solve_one(_fake_ctx(), 6.0, 4.0, "pert")
    d = dict(np.load(mc._fname(6.0, 4.0, "pert"), allow_pickle=False))
    assert bool(d["failed"]) and stamp_problem(d) is None

def test_grid_top_is_recorded_not_checked():
    # decision 37 (b): stamp_v_grid_hi is provenance only. A lap without it (saved
    # before decision 37) or on another grid is NOT refused by the stamp guard; the
    # grid is protected by mesh_convergence.check_grid and the T1 table check.
    rb = load_rulebook("r26")
    s = make_stamp(rb, min_mass("qualifying"), v_grid_hi=112.142857142857)
    assert s["stamp_v_grid_hi"] == pytest.approx(112.142857142857)
    assert "stamp_v_grid_hi" not in CHECKED_KEYS
    assert stamp_problem(s) is None
    assert stamp_problem(dict(s, stamp_v_grid_hi=100.0)) is None
    old = {k: v for k, v in s.items() if k != "stamp_v_grid_hi"}
    assert stamp_problem(old) is None
    assert np.isnan(make_stamp(rb, min_mass("qualifying"))["stamp_v_grid_hi"])


def test_setup_records_the_circuit_grid_top():
    src = (Path(__file__).resolve().parents[1] / "scripts" / "mesh_convergence.py").read_text()
    assert "v_grid_hi=float(v_grid[-1])" in src