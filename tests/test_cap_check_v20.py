"""Decision 39 (b): the v20 recharge-cap check (three starts per Monza world, best-of).

Pins:
1. The starts are the ladder's first three (ladder_w8.STARTS_K3), so the solves are
   the Step 5 references.
2. Best-of = the fastest successful lap at the nominal final eps; failed, unsuccessful
   and non-nominal laps never count.
3. run() solves only the starts not yet on disk, one setup per world.
4. The Suzuka control is read per bracket world (the v19 code asked for a world-less
   Suzuka folder, which raises since v20).
5. End to end on fake laps: P-B / P-H / P-S verdicts and the stop line.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import cap_check_circuit as cc                                    # noqa: E402
import mesh_convergence as mc                                     # noqa: E402
from stresstest.physics.mass import min_mass                      # noqa: E402
from stresstest.physics.setup_stamp import make_stamp             # noqa: E402
from stresstest.rulebook.loader import load_rulebook              # noqa: E402

H = 6.0
EPS_NOM = mc.EPS_COEF * H / mc.POLISH_RATIO


def _lap(lap, harvest, shadow, *, success=True, eps=EPS_NOM, failed=False):
    if failed:
        return dict(failed=True, name="x")
    s = np.linspace(0.0, 600.0, 101)
    v = np.full_like(s, 60.0)
    # P_k chosen so the integrated harvest equals `harvest` (C1)
    p_k = np.full_like(s, -harvest * 1000.0 * 60.0 / 600.0)
    return dict(failed=False, name="x", success=success, lap=lap, harvest=harvest,
                shadow=shadow, s=s, v=v, cum=cc.cumulative_harvest(s, v, p_k),
                eps_final=eps, h=H)


def test_starts_are_the_ladder_k3():
    import ladder_w8 as lw
    assert cc.STARTS == lw.STARTS_K3


def test_best_of_rule():
    laps = {"base": _lap(74.9, 5.0, 0.0), "pert": _lap(74.2, 6.0, 0.0),
            "pert1": _lap(74.0, 6.1, 0.0, eps=EPS_NOM * 10)}       # non-nominal: skipped
    assert cc.best_of(laps) == "pert"
    laps["pert"] = _lap(74.2, 6.0, 0.0, success=False)
    assert cc.best_of(laps) == "base"
    assert cc.best_of({"base": _lap(0, 0, 0, failed=True), "pert": None}) is None


def test_binding_rule():
    assert cc.binding(8.49, 0.1, 8.5)
    assert not cc.binding(8.49, 0.0, 8.5)          # zero shadow: uncapped
    assert not cc.binding(8.0, 0.1, 8.5)


def test_run_solves_only_missing_starts(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(cc, "monza_dir", lambda w: tmp_path / w)
    monkeypatch.setattr(mc, "stamped_exists", lambda f: f.name.endswith("_base.npz"))
    monkeypatch.setattr(mc, "setup", lambda st, k, w: calls.append(("setup", st, k, w)) or {})
    monkeypatch.setattr(mc, "solve_one", lambda ctx, ds, cap, st: calls.append((ds, cap, st)))
    cc.run(("fast",))
    assert calls == [("setup", "r26", "monza", "fast"), (6.0, 8.5, "pert"), (6.0, 8.5, "pert1")]


def _save(f, lap, harvest, shadow, failed=False):
    f.parent.mkdir(parents=True, exist_ok=True)
    st = make_stamp(load_rulebook("r26"), min_mass("qualifying"))
    if failed:
        np.savez(f, failed=True, msg="x", **st)
        return
    s = np.linspace(0.0, 600.0, 101)
    v = np.full_like(s, 60.0)
    p_k = np.full_like(s, -harvest * 1000.0 * 60.0 / 600.0)
    np.savez(f, failed=False, success=True, lap=lap, harvest=harvest, shadow=shadow,
             s=s, v=v, p_k=p_k, eps_final=EPS_NOM, h=H, **st)


def test_end_to_end_on_fake_laps(tmp_path, monkeypatch, capsys):
    def rdir(version, circuit=None, world=None):
        assert world in ("fast", "slow")                 # never world-less
        return tmp_path / str(circuit) / world
    monkeypatch.setattr(mc, "results_dir", rdir)
    for w, (lap, hv) in {"fast": (74.1, 5.9), "slow": (80.2, 7.4)}.items():
        _save(rdir("R26", "monza", w) / "ds6_r8.5_base.npz", lap + 0.5, hv - 0.4, 0.0)
        _save(rdir("R26", "monza", w) / "ds6_r8.5_pert.npz", lap, hv, 0.0)
        _save(rdir("R26", "monza", w) / "ds6_r8.5_pert1.npz", 0, 0, 0, failed=True)
        _save(rdir("R26", "suzuka", w) / "ds6_r8.5_pert.npz", lap + 16.0, 8.5, 0.15)
    mz, sz = cc.collect()
    assert cc.best_of(mz["fast"]) == "pert" and cc.best_of(sz["slow"]) == "pert"
    assert sz["fast"]["pert"]["lap"] == pytest.approx(90.1)     # each world's own folder
    assert sz["slow"]["pert"]["lap"] == pytest.approx(96.2)
    cc.report(mz, sz)
    out = capsys.readouterr().out
    assert "C1 harvest consistency (every Monza lap)        : PASS" in out
    assert "P-B Monza best-of NOT binding in either world  : PASS" in out
    assert "P-H Monza best-of harvest above v19, both worlds : PASS" in out
    assert "P-S Suzuka control binding in both worlds       : PASS" in out
    # fast world harvests less than v19 but stays slack -> only P-H missed
    _save(rdir("R26", "monza", "fast") / "ds6_r8.5_pert.npz", 74.1, 5.0, 0.0)
    cc.report(*cc.collect())
    out = capsys.readouterr().out
    assert "P-B Monza best-of NOT binding in either world  : PASS" in out
    assert "P-H Monza best-of harvest above v19, both worlds : PREDICTION MISSED" in out
    # slow world binds -> P-B missed
    _save(rdir("R26", "monza", "slow") / "ds6_r8.5_pert.npz", 80.2, 6.5, 0.0)
    _save(rdir("R26", "monza", "slow") / "ds6_r8.5_base.npz", 80.0, 8.49, 0.2)
    cc.report(*cc.collect())
    out = capsys.readouterr().out
    assert "P-B Monza best-of NOT binding in either world  : PREDICTION MISSED" in out


def test_stop_line_when_every_start_fails(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(mc, "results_dir",
                        lambda v, c=None, w=None: tmp_path / str(c) / str(w))
    for st in cc.STARTS:
        _save(tmp_path / "monza" / "fast" / f"ds6_r8.5_{st}.npz", 0, 0, 0, failed=True)
    mz, sz = cc.collect(("fast",))
    cc.report(mz, sz)
    out = capsys.readouterr().out
    assert "STOP" in out and "P-B / P-H: not judged" in out


@pytest.mark.parametrize("w", ["fast", "slow"])
def test_lap_files_in_the_ladder_folder(w):
    import ladder_w8 as lw
    lw.CIRCUIT, lw.WORLD = "monza", w
    try:
        assert cc.lap_file(w, "pert") == lw.ref_file("r26", 8.5, "pert")
    finally:
        lw.CIRCUIT, lw.WORLD = "suzuka", None