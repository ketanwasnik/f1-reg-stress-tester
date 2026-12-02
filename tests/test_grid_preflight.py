"""Decision 36: the G0 grid pre-flight (a) and the after-solve grid guard (c).

Pins:
1. The headroom rule: a peak passes at exactly v_grid_hi - 1 m/s, fails just above.
2. The failure rule's raised grid top is on the committed step, at or above
   1.06 x peak by less than one step, and keeps every committed grid point.
3. terminal_speed finds the zero crossing of drive - resistance; +inf if the car
   still accelerates at the top of the search.
4. The predictions: GP4 is the inverted one (it predicts a FAIL); a prediction with
   no case run is None.
5. The table check sees no change below the old grid top and a change above it
   (built as the kernel builds its interpolants).
6. check_grid refuses a breaching lap with GridBreachError (a ValueError, so the
   solve loops, which catch RuntimeError only, stop) and lets a clear lap through.
7. The set lists are the Step 5 ladders.
"""

from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import collocate_gate1 as cg                                     # noqa: E402
import grid_preflight as gp                                      # noqa: E402
import mesh_convergence as mc                                    # noqa: E402
from stresstest.rulebook.loader import load_rulebook             # noqa: E402

SCHED = SimpleNamespace(gears=list(range(1, 9)),
                        k=np.array([380, 300, 245, 205, 175, 152, 135, 121.0]),
                        upshift_v=np.array([31, 40, 49, 58, 67, 76, 86, 1e9]))


def test_headroom_boundary():
    assert cg.GRID_MARGIN_MS == 1.0
    assert cg.grid_headroom_ok(99.0, 100.0)
    assert not cg.grid_headroom_ok(99.0 + 1e-6, 100.0)
    assert cg.grid_headroom_ok(119.0, 120.0)
    assert not cg.grid_headroom_ok(119.5, 120.0)


@pytest.mark.parametrize("peak", [99.5, 104.37, 108.47, 112.0])
def test_raised_grid_on_step(peak):
    v_hi = gp.raised_grid_hi(peak)
    assert v_hi >= 1.06 * peak - 1e-9
    assert v_hi - 1.06 * peak < cg.V_GRID_STEP + 1e-9
    g = cg.cap_grid(v_hi)
    assert np.isclose(g[-1], v_hi)
    assert np.allclose(g[:400], cg.cap_grid(cg.V_GRID_HI))      # committed points kept
    assert cg.grid_headroom_ok(peak, v_hi)


def test_terminal_speed():
    assert gp.terminal_speed(lambda v: 1000.0 * (90.0 - v)) == pytest.approx(90.0, abs=1e-5)
    assert gp.terminal_speed(lambda v: 1.0) == float("inf")
    assert gp.terminal_speed(lambda v: -1.0) == 5.0


def _case(g0):
    return dict(G0=g0)


def test_predictions_logic():
    cases = {("suzuka", "r26", "fast"): _case(True),
             ("suzuka", "r26", "slow"): _case(True),
             ("suzuka", "r27", "fast"): _case(False),
             ("suzuka", "r27", "slow"): _case(True),
             ("monza", "r27", "fast"): _case(True)}
    p = gp.judge_predictions(cases)
    assert p == dict(GP1=True, GP2=True, GP3=True, GP4=True)
    cases[("suzuka", "r27", "fast")] = _case(True)        # no flat-cap fail -> GP4 missed
    assert gp.judge_predictions(cases)["GP4"] is False
    cases[("monza", "r27", "fast")] = _case(False)
    assert gp.judge_predictions(cases)["GP3"] is False
    assert gp.judge_predictions({("suzuka", "r27", "slow"): _case(True)})["GP1"] is None


def test_judge_case():
    c = gp.judge_case(98.0, 100.0, 97.95, 120.0)
    assert c == dict(G0=True, C1=True, C2=True)
    assert gp.judge_case(98.0, 100.0, 97.8, 120.0)["C1"] is False
    assert gp.judge_case(119.5, 130.0, 125.0, 120.0)["C2"] is False


def test_table_check_below_and_above_old_top():
    rb = load_rulebook("r26")
    t_o = cg.build_cap_tables(rb, SCHED, v_grid_hi=100.0)
    t_n = cg.build_cap_tables(rb, SCHED, v_grid_hi=gp.raised_grid_hi(104.0))
    below = gp.table_deltas(t_o, t_n, np.linspace(5.0, 98.5, 600))
    assert gp.t1_ok(below)
    assert max(below["dep"], below["tq_dep"], below["tq_har"]) == 0.0
    # a cap with a kink above the old top: the old table extrapolates the line past
    # it, the new one tabulates the kink -> the check must see a difference there
    g_o, g_n = cg.cap_grid(100.0), cg.cap_grid(gp.raised_grid_hi(104.0))

    def tabs(g):
        dep = np.where(g < 101.0, 300.0, 300.0 - 100.0 * (g - 101.0))
        pice = 3.0e5 + 500.0 * g + np.where(g < 101.0, 0.0, -2.0e4 * (g - 101.0))
        flat = np.full_like(g, 350.0)
        return g, pice, dep, flat, flat
    assert gp.t1_ok(gp.table_deltas(tabs(g_o), tabs(g_n), np.linspace(5.0, 98.0, 300)))
    d = gp.table_deltas(tabs(g_o), tabs(g_n), np.linspace(5.0, 108.0, 600))
    assert d["dep"] > 100.0 and d["pice"] > 10.0 and not gp.t1_ok(d)
    assert gp.t1_ok(dict(pice=0.0, dep=0.0, tq_dep=0.0, tq_har=0.0))
    assert not gp.t1_ok(dict(pice=0.02, dep=0.0, tq_dep=0.0, tq_har=0.0))
    assert not gp.t1_ok(dict(pice=0.0, dep=1e-5, tq_dep=0.0, tq_har=0.0))


def _ctx(v_hi):
    return dict(tables=dict(v_grid=cg.cap_grid(v_hi)), version="R27", circuit="suzuka",
                world_name="fast")


def test_check_grid_guard():
    mc.check_grid(np.array([50.0, 98.9, 60.0]), _ctx(100.0), "ok lap")
    with pytest.raises(mc.GridBreachError, match="Not saved"):
        mc.check_grid(np.array([50.0, 99.2, 60.0]), _ctx(100.0), "fast lap")
    assert issubclass(mc.GridBreachError, ValueError)
    assert not issubclass(mc.GridBreachError, RuntimeError)
    mc.check_grid(np.array([50.0, 118.9]), _ctx(120.0), "monza lap")


def test_sets_are_the_step5_ladders():
    import ladder_w8 as lw
    assert gp.sets_for("suzuka") == tuple(lw.SETS)
    assert len(gp.sets_for("suzuka")) == 8
    assert gp.sets_for("monza") == ("r26", "r27", "r27_a5")
    with pytest.raises(KeyError):
        gp.sets_for("spa")


@pytest.mark.parametrize("fname, save", [
    ("mesh_convergence.py", "np.savez(_fname(ds, rcap, start, strict, fixeps), failed=False"),
    ("ladder_w8.py", "np.savez(f, failed=False"),
    ("envelope_run.py", "np.savez(f, failed=False"),
    ("envelope_mesh_bias.py", "np.savez(f, **out, **meta)"),
])
def test_every_success_save_is_guarded(fname, save):
    """Each solve site calls check_grid on the solved lap after the solve and before
    its success save (decision 36 (c))."""
    src = (Path(__file__).resolve().parents[1] / "scripts" / fname).read_text()
    i_save = src.index(save)
    i_solve = src.rindex("solve_collocation(", 0, i_save) if fname != "envelope_mesh_bias.py" \
        else src.index("r = _solve(")
    between = src[i_solve:i_save]
    assert "check_grid(r.v, ctx" in between