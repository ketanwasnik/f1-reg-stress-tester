"""Decision 34 (a): the v20 tolerance dT, measured in both Suzuka worlds.

Pins:
1. dT = 2 x min over caps AND worlds of sigma (decision 27 rule, extended).
2. The ladder's common_dt is the DECLARED 24.9 ms (decision 35 (c)), one budget
   everywhere; the measured rule is kept for the record.
3. A world with fewer than 3 comparable laps refuses (no dT from too few laps), and
   module state (mc.OUT, mc.VERSION, WORLD) is restored either way.
4. The run refuses without a world; the K starts are the ladder's 8-start set.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import mesh_convergence as mc                                  # noqa: E402
import noise_floor as nf                                       # noqa: E402
from stresstest.physics.mass import min_mass                   # noqa: E402
from stresstest.physics.setup_stamp import make_stamp          # noqa: E402
from stresstest.rulebook.loader import load_rulebook           # noqa: E402

CAPS = (8.5, 4.0)


def _write_laps(root, world, laps_by_cap):
    from stresstest.physics.collocation import MODEL_FORM
    folder = root / "suzuka" / world / f"R26-{MODEL_FORM}"
    folder.mkdir(parents=True, exist_ok=True)
    h = nf.DS
    eps = mc.EPS_COEF * h / mc.POLISH_RATIO
    stamp = make_stamp(load_rulebook("r26"), min_mass("qualifying"))
    for cap, laps in laps_by_cap.items():
        for st, lap in zip(nf.STARTS, laps):
            np.savez(folder / f"ds{h:g}_r{cap:g}_{st}.npz", failed=False, success=True,
                     lap=lap, eps_final=eps, h=h, model_form=MODEL_FORM, **stamp)


@pytest.fixture
def root(tmp_path, monkeypatch):
    monkeypatch.setattr(mc, "OUT_ROOT", tmp_path)
    return tmp_path


def test_common_dt_is_twice_the_min_over_caps_and_worlds(root):
    rng = np.random.default_rng(0)
    sd = {("fast", 8.5): 0.030, ("fast", 4.0): 0.012,
          ("slow", 8.5): 0.020, ("slow", 4.0): 0.009}
    laps = {}
    for (w, c), s in sd.items():
        x = 90.0 + s * rng.standard_normal(nf.K)
        laps.setdefault(w, {})[c] = x
    for w in ("fast", "slow"):
        _write_laps(root, w, laps[w])
    before = (mc.OUT, mc.VERSION, nf.WORLD)
    dt, sig = nf.common_dt(CAPS)
    assert (mc.OUT, mc.VERSION, nf.WORLD) == before            # state restored
    for k, x in [((w, c), laps[w][c]) for w in laps for c in laps[w]]:
        assert sig[k] == pytest.approx(np.std(x, ddof=1))
    assert dt == pytest.approx(2.0 * min(sig.values()))
    import ladder_w8 as lw
    # decision 35 (c): the budget every run uses is the declared constant, not dt
    assert lw.common_dt() == nf.DT_DECLARED_S == pytest.approx(0.0249)


def test_too_few_laps_refuses_and_restores(root):
    _write_laps(root, "fast", {8.5: [90.0, 90.01, 90.02], 4.0: [91.0, 91.01, 91.03]})
    _write_laps(root, "slow", {8.5: [90.0, 90.01], 4.0: [91.0, 91.01, 91.03]})
    before = (mc.OUT, mc.VERSION, nf.WORLD)
    with pytest.raises(ValueError, match="sigma needs >= 3"):
        nf.common_dt(CAPS)
    assert (mc.OUT, mc.VERSION, nf.WORLD) == before


def test_starts_are_the_ladder_k8_set():
    import ladder_w8 as lw
    assert nf.STARTS == lw.STARTS_K8 and nf.K == 8


def test_run_needs_a_world(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["noise_floor.py", "run"])
    with pytest.raises(SystemExit):
        nf.main()
    assert "--world" in capsys.readouterr().err



def test_declared_dt_matches_the_flatout_resolution():
    # D-B's RES_T is built on sigma_lap = dT / 2 (decision 27): keep them in step
    from stresstest.hazard import flatout as fo
    assert nf.DT_DECLARED_S == pytest.approx(2.0 * fo.SIGMA_LAP_S)