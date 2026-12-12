"""Decision 82 (a): Melbourne in the G0 grid pre-flight.

Melbourne runs r26 only and is judged by its own prediction GPM; GP1-GP4 stay scoped
to Suzuka and Monza (they were registered for those circuits), and a bare run still
runs Suzuka and Monza only.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import grid_preflight as gp  # noqa: E402


def _c(g0):
    return dict(G0=g0)


def test_circuits_and_default():
    assert gp.CIRCUITS == ("suzuka", "monza", "melbourne")
    assert gp.DEFAULT_CIRCUITS == ("suzuka", "monza")
    assert gp.sets_for("melbourne") == ("r26",)


def test_melbourne_alone_judges_only_gpm():
    p = gp.judge_predictions({("melbourne", "r26", "fast"): _c(True),
                              ("melbourne", "r26", "slow"): _c(True)})
    assert p == dict(GP1=None, GP2=None, GP3=None, GP4=None, GPM=True)
    p = gp.judge_predictions({("melbourne", "r26", "fast"): _c(False),
                              ("melbourne", "r26", "slow"): _c(True)})
    assert p["GPM"] is False and p["GP1"] is None and p["GP2"] is None


def test_melbourne_does_not_move_gp1_gp2():
    v20 = {("suzuka", "r26", "fast"): _c(True), ("suzuka", "r26", "slow"): _c(True),
           ("suzuka", "r27", "fast"): _c(False), ("monza", "r27", "fast"): _c(True)}
    base = gp.judge_predictions(v20)
    assert "GPM" not in base
    mixed = gp.judge_predictions({**v20, ("melbourne", "r26", "fast"): _c(False),
                                  ("melbourne", "r26", "slow"): _c(False)})
    assert {k: mixed[k] for k in base} == base and mixed["GPM"] is False


def test_label():
    assert gp.MEL_LABEL == "grip not validated at Melbourne"


def _main_keys(monkeypatch, argv):
    seen = {}
    monkeypatch.setattr(sys, "argv", ["grid_preflight.py"] + argv)
    monkeypatch.setattr(gp, "report", lambda keys, built=None: seen.update(keys=keys))
    monkeypatch.setattr(gp, "run_circuit", lambda key: seen.setdefault("ran", []).append(key))
    gp.main()
    return seen


def test_bare_run_is_suzuka_monza_only(monkeypatch):
    seen = _main_keys(monkeypatch, ["run"])
    assert seen["keys"] == ["suzuka", "monza"] and seen["ran"] == ["suzuka", "monza"]
    seen = _main_keys(monkeypatch, ["run", "--circuit", "melbourne"])
    assert seen["keys"] == ["melbourne"] and seen["ran"] == ["melbourne"]