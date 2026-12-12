"""Decision 84 (a): the Melbourne recharge-cap check (7 MJ, R26, three starts per world).

Pins: the circuit switch (Monza default unchanged, Melbourne cap from the registry);
the lap files are the ladder's reference files; no Suzuka control off Monza; the judge
(binding on the best-of, C1, P-M, stop rule).
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import cap_check_circuit as cc  # noqa: E402
import mesh_convergence as mc  # noqa: E402

H = 6.0
EPS_NOM = mc.EPS_COEF * H / mc.POLISH_RATIO


@pytest.fixture
def mel(monkeypatch):
    for k in ("KEY", "CAP", "NAME"):
        monkeypatch.setattr(cc, k, getattr(cc, k))      # restored after the test
    cc.set_circuit("melbourne")


def _lap(lap, harvest, shadow, *, eps=EPS_NOM, failed=False, c1_off=0.0):
    if failed:
        return dict(failed=True, name="x")
    s = np.linspace(0.0, 600.0, 101)
    v = np.full_like(s, 60.0)
    p_k = np.full_like(s, -(harvest + c1_off) * 1000.0 * 60.0 / 600.0)
    return dict(failed=False, name="x", success=True, lap=lap, harvest=harvest,
                shadow=shadow, s=s, v=v, cum=cc.cumulative_harvest(s, v, p_k),
                eps_final=eps, h=H)


def test_monza_is_the_default():
    assert (cc.KEY, cc.CAP, cc.NAME) == ("monza", 8.5, "Monza")


def test_set_circuit_melbourne(mel):
    assert (cc.KEY, cc.CAP, cc.NAME) == ("melbourne", 7.0, "Melbourne")


def test_unknown_circuit_refused(monkeypatch):
    for k in ("KEY", "CAP", "NAME"):
        monkeypatch.setattr(cc, k, getattr(cc, k))
    with pytest.raises(ValueError, match="no registration"):
        cc.set_circuit("suzuka")


@pytest.mark.parametrize("w", ["fast", "slow"])
def test_lap_files_are_the_ladder_references(mel, monkeypatch, w):
    import ladder_w8 as lw
    monkeypatch.setattr(lw, "CIRCUIT", "melbourne")
    monkeypatch.setattr(lw, "WORLD", w)
    f = cc.lap_file(w, "base")
    assert f.name == "ds6_r7_base.npz"
    assert f == lw.ref_file("r26", 7.0, "base")
    assert f.parent == mc.results_dir("R26", "melbourne", w)


def test_run_uses_melbourne_and_7_mj(mel, tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(cc, "monza_dir", lambda w: tmp_path / w)
    monkeypatch.setattr(mc, "stamped_exists", lambda f: False)
    monkeypatch.setattr(mc, "setup", lambda st, k, w: calls.append(("setup", st, k, w)) or {})
    monkeypatch.setattr(mc, "solve_one", lambda ctx, ds, cap, st: calls.append((ds, cap, st)))
    cc.run(("slow",))
    assert calls == [("setup", "r26", "melbourne", "slow"), (6.0, 7.0, "base"),
                     (6.0, 7.0, "pert"), (6.0, 7.0, "pert1")]


def test_no_suzuka_control_off_monza(mel, monkeypatch):
    monkeypatch.setattr(cc, "monza_dir", lambda w: Path("/nonexistent") / w)
    mz, sz = cc.collect(("fast", "slow"))
    assert sz == {} and set(mz) == {"fast", "slow"}


def test_judge_binding_both_worlds(mel):
    mz = {w: {"base": _lap(80.1, 6.99, 0.2), "pert": _lap(80.0, 6.98, 0.3),
              "pert1": _lap(80.2, 6.99, 0.2)} for w in ("fast", "slow")}
    j = cc.judge_melbourne(mz)
    assert j["pm"] is True and j["c1"] is True
    assert all(o["best"] == "pert" and o["stop"].startswith("go") for o in j["worlds"].values())


def test_judge_not_binding_stops_that_world(mel):
    mz = {"fast": {"base": _lap(75.0, 6.2, 0.0), "pert": _lap(75.1, 6.99, 0.0),
                   "pert1": None},
          "slow": {"base": _lap(84.0, 6.99, 0.2), "pert": _lap(84.1, 6.99, 0.2),
                   "pert1": _lap(84.2, 6.99, 0.2)}}
    j = cc.judge_melbourne(mz)
    assert j["worlds"]["fast"]["binding"] is False and j["pm"] is False
    assert j["worlds"]["fast"]["stop"].startswith("STOP: 7 MJ not binding")
    assert j["worlds"]["slow"]["stop"].startswith("go")


def test_judge_failures_and_pending(mel):
    mz = {"fast": {k: _lap(0, 0, 0, failed=True) for k in cc.STARTS},
          "slow": {"base": None, "pert": None, "pert1": None}}
    j = cc.judge_melbourne(mz)
    assert j["worlds"]["fast"]["stop"].startswith("STOP: no successful")
    assert j["worlds"]["slow"]["stop"].startswith("pending")
    assert j["pm"] is None


def test_judge_harvest_short_of_cap_is_not_binding(mel):
    j = cc.judge_melbourne({"fast": {"base": _lap(80.0, 6.94, 0.2)}})
    assert j["worlds"]["fast"]["binding"] is False       # 6.94 < 7 - 0.05


def test_c1_catches_a_mismatch(mel):
    j = cc.judge_melbourne({"fast": {"base": _lap(80.0, 6.99, 0.2, c1_off=0.2)}})
    assert j["c1"] is False


def test_main_flag(monkeypatch):
    seen = {}
    for k in ("KEY", "CAP", "NAME"):
        monkeypatch.setattr(cc, k, getattr(cc, k))
    monkeypatch.setattr(sys, "argv", ["cap_check_circuit.py", "report", "--circuit", "melbourne"])
    monkeypatch.setattr(cc, "collect", lambda worlds: ({}, {}))
    monkeypatch.setattr(cc, "report", lambda mz, sz: seen.update(key=cc.KEY, cap=cc.CAP))
    monkeypatch.setattr(cc, "make_figures", lambda mz, sz: None)
    cc.main()
    assert seen == dict(key="melbourne", cap=7.0)


def test_report_routes_melbourne(mel, capsys):
    mz = {w: {"base": _lap(80.0, 6.99, 0.2), "pert": None, "pert1": None}
          for w in ("fast", "slow")}
    cc.report(mz, {})
    out = capsys.readouterr().out
    assert "grip not validated at Melbourne" in out and "P-M Melbourne" in out
    assert "P-B" not in out and "Suzuka" not in out


def test_bare_run_stays_monza(monkeypatch):
    seen = {}
    for k in ("KEY", "CAP", "NAME"):
        monkeypatch.setattr(cc, k, getattr(cc, k))
    monkeypatch.setattr(sys, "argv", ["cap_check_circuit.py", "report"])
    monkeypatch.setattr(cc, "collect", lambda worlds: ({}, {}))
    monkeypatch.setattr(cc, "report", lambda mz, sz: seen.update(key=cc.KEY, cap=cc.CAP))
    monkeypatch.setattr(cc, "make_figures", lambda mz, sz: None)
    cc.main()
    assert seen == dict(key="monza", cap=8.5)


def test_one_world_cannot_judge_pm(mel):
    j = cc.judge_melbourne({"fast": {"base": _lap(80.0, 6.99, 0.2)}})
    assert j["worlds"]["fast"]["binding"] is True and j["pm"] is None