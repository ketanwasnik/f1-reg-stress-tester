"""Decisions 94 / 99: D-C solve driver (run order, stop rule, check M, cells, run loop).

The run loop is exercised on a simulated disk: point_state reads a dict that the
stand-in solve_one fills, so the K = 3 escalation, the stop rule and the SKIP / REUSE
handling run without a solver.
"""
import sys
import types
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import dc_points as dp  # noqa: E402
import dc_run as dr  # noqa: E402


def _pts(knob):
    return [p for p in dr.run_order() if p.knob == knob]


def test_constants():
    assert dr.DS == 6.0 and dr.DT_S == 0.0249
    assert dr.TERMINALS == {"A": (("suzuka", "slow"), ("monza", "fast")),
                            "B": (("monza", "slow"), ("suzuka", "fast"))}
    cells = [c for t in dr.TERMINALS.values() for c in t]
    assert sorted(cells) == sorted((c, w) for c in dp.CIRCUITS for w in dp.WORLDS)


def test_run_order():
    order = [(p.knob, p.value) for p in dr.run_order()]
    assert order == [("C5.2.10", 7.0), ("C5.2.10", 5.0),
                     ("C5.2.7", 325.0), ("C5.2.7", 300.0), ("C5.2.7", 375.0),
                     ("C5.2.8", 345.0), ("C5.2.8", 335.0),
                     ("C5.2.9", 3.5), ("C5.2.9", 3.0), ("C5.2.9", 4.5)]
    assert dr.run_order(tuple(reversed(dp.POINTS))) == dr.run_order()   # sorts, not copies


def test_stop_rule():
    p325, p300, p375 = _pts("C5.2.7")
    assert dr.stopped([(p325, "ALL FAILED"), (p300, "SOLVE"), (p375, "SOLVE")]) == {p300}
    assert dr.stopped([(p325, "REUSE"), (p300, "ALL FAILED"), (p375, "SOLVE")]) == set()
    assert dr.stopped([(p325, "SOLVE"), (p300, "SOLVE"), (p375, "ALL FAILED")]) == set()
    q7, q5 = _pts("C5.2.10")
    assert dr.stopped([(q7, "SKIP"), (q5, "SOLVE")]) == set()


def test_check_m():
    down, up = _pts("C5.2.7")[0], _pts("C5.2.7")[2]
    a = 90.0
    assert dr.check_m(down, a + 0.5, a) is True
    assert dr.check_m(down, a - 0.0249, a) is True          # inside Delta-T
    assert dr.check_m(down, a - 0.0250, a) is False
    assert dr.check_m(up, a - 0.5, a) is True
    assert dr.check_m(up, a + 0.0249, a) is True
    assert dr.check_m(up, a + 0.0250, a) is False
    assert dr.check_m(down, None, a) is None and dr.check_m(down, a, None) is None


def test_parse_cells():
    assert dr.parse_cells(["suzuka:slow", "monza:fast"]) == [("suzuka", "slow"),
                                                            ("monza", "fast")]
    with pytest.raises(ValueError):
        dr.parse_cells(["spa:fast"])
    with pytest.raises(ValueError):
        dr.parse_cells(["suzuka:slow", "suzuka:slow"])


class _Disk:
    """Simulated lap files: {(stem, cap): {start: lap or None (failed)}}."""

    def __init__(self, force8, laps):
        self.files, self.force8, self.laps, self.solved = {}, force8, laps, []

    def state(self, stem, cap):
        f = self.files.get((stem, cap), {})
        k3, k8 = ("base", "pert", "pert1"), ("base", "pert", "pert1", "pert2", "pert3",
                                              "pert4", "pert5", "pert6")
        if self.force8:
            need = k8
        elif not all(k in f for k in k3):
            need = k3
        else:
            ok = sorted(v for k, v in f.items() if k in k3 and v is not None)
            need = k8 if len(ok) < 3 or ok[1] - ok[0] > 0.005 else k3
        ok = sorted(((k, v) for k, v in f.items() if k in need and v is not None),
                    key=lambda kv: kv[1])
        rk = [(k, dict(lap=v, harvest=8.499, v=[90.0], stamp_q_d=0.5, stamp_mu=1.6,
                       stamp_q_l=3.3)) for k, v in ok]
        return rk, list(need), [k for k in need if k not in f]

    def solve(self, ctx, ds, cap, k):
        self.solved.append((ctx["stem"], cap, k))
        self.files.setdefault((ctx["stem"], cap), {})[k] = self.laps(ctx["stem"], cap, k)


def _wire(monkeypatch, disk, anchor_lap=90.0):
    monkeypatch.setattr(dp, "point_state", disk.state)
    monkeypatch.setattr(dp, "world_values", lambda c, w: (0.5, 1.6, 3.3))
    monkeypatch.setattr(dp, "_set", lambda c, w: None)
    monkeypatch.setattr(dr, "anchor_of", lambda c, w: (
        dict(start="pert", harvest=8.499, vmax=348.0), anchor_lap))
    mc = types.SimpleNamespace(OUT=None, solve_one=disk.solve,
                               setup=lambda stem, c, w: dict(
                                   stem=stem, version=stem.upper(), soc=4, ers=350))
    monkeypatch.setitem(sys.modules, "mesh_convergence", mc)
    fi = types.SimpleNamespace(ref_dir=lambda stem: Path("/nonexistent") / stem)
    monkeypatch.setitem(sys.modules, "flatout_index", fi)
    monkeypatch.setattr(Path, "mkdir", lambda self, **kw: None)


def test_run_loop_escalates_and_stops(monkeypatch):
    def laps(stem, cap, k):
        if stem == "r26_dc_ers325":
            return None                                     # every start fails
        if stem == "r26" and cap == 7.0:
            return {"base": 90.1, "pert": 90.2, "pert1": 90.3}.get(k, 90.15)
        return {"base": 91.0, "pert": 91.001}.get(k, 91.002)
    disk = _Disk(False, laps)
    _wire(monkeypatch, disk)
    dr.run([("suzuka", "fast")])
    by = {}
    for stem, cap, k in disk.solved:
        by.setdefault((stem, cap), []).append(k)
    assert len(by[("r26", 7.0)]) == 8                       # 100 ms spread: escalated
    assert len(by[("r26", 5.0)]) == 3                       # within 5 ms: K = 3
    assert len(by[("r26_dc_ers325", 8.5)]) == 8             # 3 failed -> K = 8, all fail
    assert ("r26_dc_ers300", 8.5) not in by                 # STOPPED below ALL FAILED
    assert len(by[("r26_l_ers", 8.5)]) == 3                 # context point still runs
    assert len(by[("r26_dc_soc30", 8.5)]) == 3


def test_run_loop_skips_and_forced_k8(monkeypatch):
    disk = _Disk(True, lambda stem, cap, k: 95.0)
    _wire(monkeypatch, disk)
    monkeypatch.setattr(dr, "anchor_of", lambda c, w: (
        dict(start="pert6", harvest=8.501, vmax=310.6), 95.0))
    dr.run([("suzuka", "slow")])
    stems = {s for s, _, _ in disk.solved}
    assert "r26_dc_v0345" not in stems and "r26_dc_v0335" not in stems   # idle v0
    assert all(len([1 for s2, c2, _ in disk.solved if (s2, c2) == (s, c)]) == 8
               for s, c, _ in disk.solved)


def test_run_skips_cell_without_anchor(monkeypatch, capsys):
    disk = _Disk(False, lambda *a: 90.0)
    _wire(monkeypatch, disk)
    monkeypatch.setattr(dr, "anchor_of", lambda c, w: (None, None))
    dr.run([("monza", "fast")])
    assert disk.solved == [] and "anchor r26 8.5 MJ missing" in capsys.readouterr().out