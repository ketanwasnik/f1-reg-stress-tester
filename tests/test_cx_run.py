"""Crossover solve driver: order, probe, start sets, stop rule, predictions."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import cx_run as cx                                              # noqa: E402
from ladder_w8 import ESC_GAP_S, STARTS_K3, STARTS_K8            # noqa: E402
from flatout_index import WARM_STARTS                            # noqa: E402
from stresstest.world.circuits import LAMBDAS                    # noqa: E402

K8 = STARTS_K8


def laps8(base=80.0, step=0.0, fail=()):
    return {k: (None if k in fail else base + i * step) for i, k in enumerate(K8)}


# ------------------------------------------------------------ frozen inputs ----
def test_frozen_rows_and_laps():
    rows, laps = cx.frozen()
    assert rows[("L2", "suzuka")] == pytest.approx((-1.7672402974233705, 10.562038770626941))
    assert rows[("D2", "monza")] == pytest.approx((-1.3309644453456002, 0.3872401051648495))
    assert laps[("suzuka", "fast", "r26")] == pytest.approx(90.22633924390158)
    assert laps[("monza", "slow", "r27")] == pytest.approx(81.4459751556999)
    assert len(laps) == 8


def test_line_crossing():
    assert cx.line_crossing(-1.7672, 10.5620) == pytest.approx(0.14334, abs=1e-4)
    assert cx.line_crossing(-1.3310, 0.3872) == pytest.approx(0.77465, abs=1e-4)
    assert cx.line_crossing(-1.0, -2.0) is None
    assert cx.line_crossing(1.0, 2.0) is None
    assert cx.line_crossing(0.0, 2.0) == 0.0


def test_order_is_the_registered_one():
    assert cx.order_now() == [("suzuka", "lam50"), ("monza", "lam50"),
                              ("suzuka", "lam25"), ("monza", "lam75"),
                              ("suzuka", "lam75"), ("monza", "lam25")]


def test_order_without_crossing_takes_lowest():
    o = cx.cell_order(LAMBDAS, {"suzuka": None, "monza": 0.9})
    assert o[:4] == [("suzuka", "lam50"), ("monza", "lam50"),
                     ("suzuka", "lam25"), ("monza", "lam75")]
    assert len(set(o)) == 6


# ------------------------------------------------------------------ probe ------
def test_probe_verdicts():
    assert cx.probe_verdict({k: 80.0 for k in K8[:7]}, K8) == (None, None)
    v, r = cx.probe_verdict(laps8(step=ESC_GAP_S / 7), K8)
    assert v is True and r == pytest.approx(ESC_GAP_S)
    v, r = cx.probe_verdict(laps8(step=ESC_GAP_S / 7 * 1.01), K8)
    assert v is False
    assert cx.probe_verdict(laps8(fail=K8[1:]), K8) == (False, None)
    assert cx.probe_verdict(laps8(fail=K8), K8) == (False, None)
    v, r = cx.probe_verdict(laps8(step=0.0, fail=K8[2:]), K8)
    assert v is True and r == 0.0


def test_probe_edge_is_inclusive():
    laps = {k: 0.0 for k in K8}
    laps[K8[-1]] = ESC_GAP_S                  # range exactly the gate, no rounding
    assert cx.probe_verdict(laps, K8) == (True, ESC_GAP_S)


# ------------------------------------------------------------- start sets ------
def test_ref_need():
    assert cx.item_need("ref", "r26", "suzuka", {}, None) == K8
    assert cx.item_need("ref", "r27", "suzuka", {}, None) is None
    assert cx.item_need("ref", "r27", "suzuka", {}, False) == K8
    assert cx.item_need("ref", "r27", "suzuka", {}, True) == STARTS_K3
    agree = {"base": 80.0, "pert": 80.001, "pert1": 80.002}
    assert cx.item_need("ref", "r27", "suzuka", agree, True) == STARTS_K3
    apart = {"base": 80.0, "pert": 80.0 + 2 * ESC_GAP_S, "pert1": 80.1}
    assert cx.item_need("ref", "r27", "suzuka", apart, True) == K8


def test_free_need_fallback_and_ladder():
    assert cx.item_need("free", "r26", "monza", {}, True) == STARTS_K3
    assert cx.item_need("free", "r26", "monza", {k: None for k in STARTS_K3}, True) \
        == WARM_STARTS
    one = {"base": None, "pert": 75.0, "pert1": None}
    assert cx.item_need("free", "r26", "monza", one, True) == STARTS_K3
    assert cx.item_need("free", "r27", "monza", {k: None for k in STARTS_K3}, True) == K8
    assert cx.item_need("free", "r27", "monza", {}, True) == STARTS_K3


# --------------------------------------------------------------- cell state ----
def states(rows):
    return [(r[0], r[1], r[2]) for r in rows]


def test_suzuka_cell_flow():
    rows, probe = cx.cell_state("suzuka", {})
    assert states(rows) == [("ref", "r26", "TODO"), ("ref", "r27", "WAIT")]
    assert rows[0][4] == K8 and probe == (None, None)
    files = {("ref", "r26"): laps8()}
    rows, probe = cx.cell_state("suzuka", files)
    assert states(rows) == [("ref", "r26", "DONE"), ("ref", "r27", "TODO")]
    assert rows[1][4] == STARTS_K3 and probe[0] is True
    files[("ref", "r27")] = {k: 79.0 for k in STARTS_K3}
    rows, _ = cx.cell_state("suzuka", files)
    assert [r[2] for r in rows] == ["DONE", "DONE"]
    assert rows[1][5] == ("base", 79.0)


def test_failed_probe_forces_k8_for_r27():
    files = {("ref", "r26"): laps8(step=0.01), ("ref", "r27"): {k: 79.0 for k in STARTS_K3}}
    rows, probe = cx.cell_state("suzuka", files)
    assert probe[0] is False
    assert rows[1][2] == "TODO" and rows[1][4] == K8[3:]


def test_monza_cell_to_warm_starts():
    files = {("ref", "r26"): laps8(), ("ref", "r27"): {k: 79.0 for k in STARTS_K3}}
    rows, _ = cx.cell_state("monza", files)
    assert states(rows)[2:] == [("free", "r26", "TODO"), ("free", "r27", "WAIT")]
    files[("free", "r26")] = {k: None for k in STARTS_K3}
    rows, _ = cx.cell_state("monza", files)
    assert rows[2][2] == "TODO" and rows[2][4] == WARM_STARTS
    files[("free", "r26")].update({k: None for k in WARM_STARTS})
    rows, _ = cx.cell_state("monza", files)
    assert [r[2] for r in rows] == ["DONE", "DONE", "ALL FAILED", "STOPPED"]


def test_ref_all_failed_stops_the_cell():
    files = {("ref", "r26"): laps8(fail=K8)}
    rows, _ = cx.cell_state("monza", files)
    assert [r[2] for r in rows] == ["ALL FAILED", "STOPPED", "STOPPED", "STOPPED"]


def test_world_mismatch_stops_the_cell():
    rows, _ = cx.cell_state("suzuka", {("ref", "r26"): laps8()}, {("ref", "r26")})
    assert [r[2] for r in rows] == ["WORLD MISMATCH", "STOPPED"]


def test_best_is_over_the_required_starts_only():
    files = {("ref", "r26"): laps8(base=80.0, step=0.0001),
             ("ref", "r27"): {"base": 79.01, "pert": 79.0, "pert1": 79.002,
                              "pert5": 70.0}}
    rows, _ = cx.cell_state("suzuka", files)
    assert rows[1][5] == ("pert", 79.0)


# -------------------------------------------------------------- predictions ----
def test_pt():
    assert cx.pt_ok(85.0, 80.0, 90.0, 0.0249) is True
    assert cx.pt_ok(80.0 - 0.0249, 80.0, 90.0, 0.0249) is True
    assert cx.pt_ok(90.0 + 0.0249 + 1e-9, 80.0, 90.0, 0.0249) is False
    assert cx.pt_ok(80.0 - 0.025, 80.0, 90.0, 0.0249) is False
    assert cx.pt_ok(None, 80.0, 90.0, 0.0249) is None


def _cell(probe, ref_states=("DONE", "DONE")):
    rows = [("ref", s, st, (), (), None) for s, st in zip(cx.SETS, ref_states)]
    return rows, (probe, None)


def test_judge():
    cells = {("suzuka", "lam25"): _cell(False), ("monza", "lam25"): _cell(False),
             ("suzuka", "lam75"): _cell(True), ("monza", "lam75"): _cell(True)}
    assert cx.judge(cells) == dict(PX0=True, PK1=True, PK2=True)
    cells[("monza", "lam75")] = _cell(False)
    assert cx.judge(cells)["PK2"] is False
    cells[("monza", "lam75")] = _cell(None, ("TODO", "WAIT"))
    j = cx.judge(cells)
    assert j["PK2"] is None and j["PX0"] is None
    cells[("suzuka", "lam50")] = _cell(True, ("DONE", "ALL FAILED"))
    assert cx.judge(cells)["PX0"] is False
    assert cx.judge({("suzuka", "lam50"): _cell(True)})["PK1"] is None


def test_parse_cells_keeps_run_order():
    order = cx.order_now()
    assert cx.parse_cells(["monza:lam25", "suzuka:lam50"], order) == [
        ("suzuka", "lam50"), ("monza", "lam25")]
    with pytest.raises(ValueError):
        cx.parse_cells(["monza:slow"], order)
    with pytest.raises(ValueError):
        cx.parse_cells(["monza:lam25", "monza:lam25"], order)


# ------------------------------------------------ stand-in smoke (no solver) ---
Q = (0.49135, 1.657, 3.905)


@pytest.fixture
def stub(tmp_path, monkeypatch):
    import numpy as np
    import dc_points
    import mesh_convergence as mc
    from stresstest.physics.collocation import MODEL_FORM
    from stresstest.physics.setup_stamp import make_stamp
    from stresstest.rulebook.loader import load_rulebook
    import flatout_index as fi
    import ladder_w8 as lw
    for mod in (fi, lw):                        # cx._set writes these globals
        monkeypatch.setattr(mod, "CIRCUIT", mod.CIRCUIT)
        monkeypatch.setattr(mod, "WORLD", mod.WORLD)
    monkeypatch.setattr(mc, "OUT_ROOT", tmp_path)
    monkeypatch.setattr(dc_points, "world_values", lambda c, w: Q)
    calls = []
    plan = {}                                   # (stem, cap, start) -> lap or None

    def setup(stem, c, w):
        return dict(version=load_rulebook(stem).name, stem=stem, soc=4.0)

    def solve_one(ctx, ds, cap, k, warm_src=None, warm_meta=None):
        lap = plan.get((ctx["stem"], cap, k), 80.0)
        calls.append((ctx["stem"], cap, k, ctx["soc"],
                      None if warm_src is None else float(warm_src["E"][0])))
        h = 6.0
        np.savez(mc.OUT / f"ds{ds:g}_r{cap:g}_{k}.npz", failed=False,
                 success=lap is not None, model_form=MODEL_FORM, h=h,
                 eps_final=mc.EPS_COEF * h / mc.POLISH_RATIO,
                 lap=80.0 if lap is None else lap, E=np.linspace(4.0, 0.5, 5),
                 **make_stamp(load_rulebook(ctx["stem"]), 772.0, *Q))
    monkeypatch.setattr(mc, "setup", setup)
    monkeypatch.setattr(mc, "solve_one", solve_one)
    return calls, plan


def test_run_monza_cell_end_to_end(stub, capsys):
    calls, plan = stub
    plan.update({("r27", 8.5, k): 79.0 for k in K8})
    plan.update({("r26", 40.0, k): None for k in STARTS_K3})
    plan.update({("r26", 40.0, k): 70.0 for k in WARM_STARTS})
    plan.update({("r27", 40.0, k): 69.0 for k in K8})
    cx.run([("monza", "lam50")])
    seq = [(s, cap, k) for s, cap, k, _, _ in calls]
    assert seq == ([("r26", 8.5, k) for k in K8] + [("r27", 8.5, k) for k in STARTS_K3]
                   + [("r26", 40.0, k) for k in STARTS_K3]
                   + [("r26", 40.0, k) for k in WARM_STARTS]
                   + [("r27", 40.0, k) for k in STARTS_K3])
    soc = {(s, cap): sc for s, cap, _, sc, _ in calls}
    assert soc[("r26", 40.0)] == 40.0 and soc[("r26", 8.5)] == 4.0
    warm = [e0 for s, cap, k, _, e0 in calls if k in WARM_STARTS]
    assert warm == [40.0] * 3
    assert all(e0 is None for s, cap, k, _, e0 in calls if k not in WARM_STARTS)
    states, j = cx.check([("monza", "lam50")])
    rows, probe = states[("monza", "lam50")]
    assert [r[2] for r in rows] == ["DONE"] * 4 and probe == (True, 0.0)
    assert rows[2][5] == ("wref", 70.0)
    out = capsys.readouterr().out
    assert "PT r26: PASS" in out and "PT r27: PASS" in out
    calls.clear()
    cx.run([("monza", "lam50")])                # resumes from disk: nothing to do
    assert calls == []


def test_suzuka_cell_k8_after_failed_probe(stub):
    calls, plan = stub
    plan.update({("r26", 8.5, k): 95.0 + 0.01 * i for i, k in enumerate(K8)})
    cx.run([("suzuka", "lam25")])
    assert [k for s, cap, k, _, _ in calls if s == "r27"] == list(K8)
    assert all(cap == 8.5 for _, cap, _, _, _ in calls)


def test_world_mismatch_on_disk(stub, monkeypatch):
    import dc_points
    calls, _ = stub
    cx.run([("suzuka", "lam75")])
    monkeypatch.setattr(dc_points, "world_values", lambda c, w: (0.5, 1.657, 3.905))
    calls.clear()
    states, _ = cx.check([("suzuka", "lam75")], show=False)
    assert [r[2] for r in states[("suzuka", "lam75")][0]] == ["WORLD MISMATCH", "STOPPED"]
    cx.run([("suzuka", "lam75")])
    assert calls == []