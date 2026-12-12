"""Decisions 87-98: D-C knob points (table, SWEEP overlays, skip rules, status).

The 40-point table is pinned to the locked decisions; each SWEEP overlay must change
only its own article of r26 and keep the R26 qualifying deploy mode; the skip rules
and the status logic are exercised on synthetic anchors.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import dc_points as dp  # noqa: E402
from stresstest.rulebook.audit import audit_rulebook  # noqa: E402
from stresstest.rulebook.loader import load_rulebook  # noqa: E402
from stresstest.rulebook.models import Tag  # noqa: E402
from stresstest.rulebook.session import quali_deploy_curve, quali_deploy_key  # noqa: E402

SWEEP_STEMS = {"r26_dc_ers325": "C5.2.7", "r26_dc_ers300": "C5.2.7",
               "r26_dc_v0345": "C5.2.8", "r26_dc_v0335": "C5.2.8",
               "r26_dc_soc35": "C5.2.9", "r26_dc_soc30": "C5.2.9"}


def test_registered_constants():
    import cap_check_circuit as cc
    assert dp.TAU_MJ == cc.HARV_TOL == 0.05
    assert (dp.ANCHOR_SET, dp.ANCHOR_CAP) == ("r26", 8.5)
    assert dp.CIRCUITS == ("suzuka", "monza") and dp.WORLDS == ("fast", "slow")
    assert dp.KNOB_ORDER == ("C5.2.10", "C5.2.7", "C5.2.8", "C5.2.9")


def test_point_table_matches_decisions():
    got = {(p.knob, p.value, p.stem, p.cap, p.tag, p.context) for p in dp.POINTS}
    assert got == {
        ("C5.2.10", 7.0, "r26", 7.0, "REG", False),
        ("C5.2.10", 5.0, "r26", 5.0, "SWEEP", False),
        ("C5.2.7", 325.0, "r26_dc_ers325", 8.5, "SWEEP", False),
        ("C5.2.7", 300.0, "r26_dc_ers300", 8.5, "SWEEP", False),
        ("C5.2.7", 375.0, "r26_l_ers", 8.5, "REG", True),
        ("C5.2.8", 345.0, "r26_dc_v0345", 8.5, "SWEEP", False),
        ("C5.2.8", 335.0, "r26_dc_v0335", 8.5, "SWEEP", False),
        ("C5.2.9", 3.5, "r26_dc_soc35", 8.5, "SWEEP", False),
        ("C5.2.9", 3.0, "r26_dc_soc30", 8.5, "SWEEP", False),
        ("C5.2.9", 4.5, "r26_l_soc", 8.5, "REG", True)}
    assert len(dp.POINTS) * len(dp.CIRCUITS) * len(dp.WORLDS) == 40
    for knob in dp.KNOB_ORDER:                        # nearest the anchor first
        vals = [p.value for p in dp.POINTS if p.knob == knob and not p.context]
        assert vals == sorted(vals, reverse=True)


@pytest.mark.parametrize("stem", sorted(SWEEP_STEMS))
def test_sweep_overlay_changes_only_its_article(stem):
    base, rb = load_rulebook("r26"), load_rulebook(stem)
    art = SWEEP_STEMS[stem]
    changed = {a for a in base.articles() if base[a] != rb[a]}
    assert changed == {art}
    assert rb[art].tag is Tag.SWEEP and audit_rulebook(rb) == []
    assert quali_deploy_key(rb) == "overtake_active"


def test_sweep_overlay_values():
    p = {s: load_rulebook(s) for s in SWEEP_STEMS}
    assert p["r26_dc_ers325"]["C5.2.7"].value == 325.0
    assert p["r26_dc_ers300"]["C5.2.7"].value == 300.0
    assert p["r26_dc_soc35"]["C5.2.9"].value == 3.5
    assert p["r26_dc_soc30"]["C5.2.9"].value == 3.0
    base = load_rulebook("r26")["C5.2.8"].value
    for stem, v0 in (("r26_dc_v0345", 345.0), ("r26_dc_v0335", 335.0)):
        modes = p[stem]["C5.2.8"].value
        assert modes["overtake_inactive"] == base["overtake_inactive"]
        assert modes["power_limited_sector"] == base["power_limited_sector"]
        seg = quali_deploy_curve(p[stem])["segments"]
        assert seg[0] == {"in_min": None, "in_max": v0, "slope": -20.0,
                          "intercept": 20.0 * v0}
        assert seg[1] == {"in_min": v0, "in_max": None, "slope": 0.0, "intercept": 0.0}


def test_reg_context_points_are_the_ladder_files():
    assert load_rulebook("r26_l_ers")["C5.2.7"].value == 375.0
    assert load_rulebook("r26_l_soc")["C5.2.9"].value == 4.5
    for s in ("r26_l_ers", "r26_l_soc"):
        assert {load_rulebook(s)[a].tag for a in ("C5.2.7", "C5.2.9")} == {Tag.REG}


def test_plateau_end_and_r26_anchor():
    assert dp.plateau_end_kph(355.0, 350.0) == 337.5          # R26 ii, session.py
    assert dp.plateau_end_kph(345.0, 350.0) == 327.5
    assert dp.plateau_end_kph(335.0, 350.0) == 317.5
    assert dp.plateau_end_kph(355.0, 300.0) == 340.0
    assert dp.anchor_p7() == 350.0


def test_idle_cap_boundary():
    assert dp.idle_cap(6.557, 7.0)                            # Monza fast 8.5 MJ, run 1
    assert not dp.idle_cap(6.557, 5.0)
    assert dp.idle_cap(6.95, 7.0)                             # exactly harvest + tau
    assert not dp.idle_cap(6.951, 7.0)
    assert not dp.idle_cap(8.499, 7.0)


def test_idle_v0_boundary():
    cell = dp.cell_kph()
    assert cell == pytest.approx(95.0 / 399.0 * 3.6)
    end = dp.plateau_end_kph(335.0, 350.0)
    assert dp.idle_v0(310.6, 335.0, 350.0, cell)              # Suzuka slow L2 value
    assert not dp.idle_v0(end - cell, 335.0, 350.0, cell)     # strict: at the margin
    assert dp.idle_v0(end - cell - 1e-6, 335.0, 350.0, cell)
    assert not dp.idle_v0(348.1, 345.0, 350.0, cell)


def _pt(knob):
    return next(p for p in dp.POINTS if p.knob == knob)


def test_skip_reason_by_knob():
    cell = dp.cell_kph()
    idle = dict(harvest=6.557, vmax=300.0)
    busy = dict(harvest=8.499, vmax=350.0)
    assert "idle cap" in dp.skip_reason(_pt("C5.2.10"), idle, 350.0, cell)
    assert dp.skip_reason(_pt("C5.2.10"), busy, 350.0, cell) is None
    assert "idle v0" in dp.skip_reason(_pt("C5.2.8"), idle, 350.0, cell)
    assert dp.skip_reason(_pt("C5.2.8"), busy, 350.0, cell) is None
    for k in ("C5.2.7", "C5.2.9"):                            # never skipped
        assert dp.skip_reason(_pt(k), idle, 350.0, cell) is None
    assert dp.skip_reason(_pt("C5.2.10"), None, 350.0, cell) is None


def test_world_problem():
    lap = dict(stamp_q_d=0.4798, stamp_mu=1.6575, stamp_q_l=3.3321)
    assert dp.world_problem(lap, 0.4798, 1.6575, 3.3321, 1e-9) is None
    assert "stamp_q_d" in dp.world_problem(lap, 0.9347, 1.6575, 3.3321, 1e-9)
    assert "no stamp_mu" in dp.world_problem(dict(stamp_q_d=0.4798), 0.4798, 1, 1, 1e-9)


def test_status():
    assert dp.status([], 3, None, "idle") == "SKIP"
    assert dp.status(["pert"], 2, None, None) == "SOLVE"
    assert dp.status([], 0, None, None) == "ALL FAILED"
    assert dp.status([], 3, None, None) == "REUSE"
    assert dp.status([], 3, "stamp_q_d differs", None) == "WORLD MISMATCH"