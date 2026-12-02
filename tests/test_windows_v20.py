"""Decision 38 (a): the v20 window checks, and the import fix they needed.

Pins:
1. hazard_windows_suzuka imports (it resolved a world-less Suzuka results folder at
   import and raised, breaking every importer of build_windows, incl. ladder_w8 and
   windows_circuit); its folders are per bracket world.
2. W7: the v20 W8 nodes must equal the nodes of every archived v19 W8 envelope file;
   only folders ending in '_v19' are read; no file / disagreeing files -> FAIL.
3. M4 (windows_circuit.same_window_in, mirrors ladder_w8.w8_window): a window is found
   in another mu build iff exactly one window has its apex pair and its nodes are
   identical; an index shift elsewhere does not matter, a split does.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from stresstest.hazard.windows import HazardWindow                       # noqa: E402


def test_window_modules_import():
    import hazard_windows_suzuka as hws
    import ladder_w8
    import windows_circuit
    assert hws.WORLDS == ("fast", "slow")
    assert callable(ladder_w8.w8_window) and callable(windows_circuit.run)
    assert not hasattr(hws, "RES")              # no folder resolved at import


def test_results_folder_per_world():
    import hazard_windows_suzuka as hws
    f, s = hws.res_dir("fast"), hws.res_dir("slow")
    assert f.parts[-3:-1] == ("suzuka", "fast") and s.parts[-3:-1] == ("suzuka", "slow")
    assert f.name.startswith("R26-")
    with pytest.raises(ValueError, match="bracketed"):
        hws.res_dir(None)


def test_best_of_reads_the_world_folder(monkeypatch):
    import hazard_windows_suzuka as hws
    seen = []

    def fake(d, ds, cap):
        seen.append((d, ds, cap))
        return dict(lap=90.0, s=np.arange(3.0), v=np.ones(3)), "pert"
    monkeypatch.setattr(hws, "load_best", fake)
    lap, start, _, _ = hws.best_of(4.0, "slow")
    assert (lap, start) == (90.0, "pert")
    assert seen == [(hws.res_dir("slow"), 6.0, 4.0)]


def test_w7_identity():
    import hazard_windows_suzuka as hws
    n = np.arange(100, 160)
    assert hws.w7_identity(n, {"a": n, "b": n.copy()})[0]
    ok, why = hws.w7_identity(n, {})
    assert not ok and "no archived" in why
    ok, why = hws.w7_identity(n, {"a": n, "b": n[1:]})
    assert not ok and "disagree" in why
    assert not hws.w7_identity(n, {"a": n[:-1]})[0]
    assert not hws.w7_identity(n + 1, {"a": n})[0]


def test_v19_files_only(tmp_path):
    import hazard_windows_suzuka as hws
    n = np.arange(10, 20)
    for sub, nodes in (("ladder_w8_v19/R26-x", n),
                       ("R26-c5221inv_v19", n),
                       ("ladder_suzuka_W08/fast/R26-x", n[:3])):     # v20: ignored
        (tmp_path / sub).mkdir(parents=True)
        np.savez(tmp_path / sub / "ds6_W08_max_r8.5_ref.npz", nodes=nodes)
    np.savez(tmp_path / "ladder_w8_v19" / "R26-x" / "ds6_W10_max_r8.5_ref.npz",
             nodes=n[:2])                                             # other window
    got = hws.v19_w8_nodes(tmp_path)
    assert len(got) == 2 and all(np.array_equal(v, n) for v in got.values())
    assert hws.w7_identity(n, got)[0]


def _w(i, a, b, nodes):
    nodes = np.asarray(nodes)
    return HazardWindow(i, float(a), float(b), float(b - a), 1.0, 1.0, nodes, False)


def test_same_window_in():
    from windows_circuit import same_window_in
    w6 = _w(6, 5090, 5700, np.arange(800, 900))
    base = [_w(i, 100 * i, 100 * i + 50, [i]) for i in range(6)] + [w6]
    assert same_window_in(w6, base)
    shifted = [_w(0, 10, 20, [0])] + [_w(i + 1, x.apex_in, x.apex_out, x.nodes)
                                     for i, x in enumerate(base)]
    assert same_window_in(w6, shifted)                      # index shift elsewhere: ok
    split = base[:6] + [_w(6, 5090, 5300, np.arange(800, 840)),
                        _w(7, 5300, 5700, np.arange(840, 900))]
    assert not same_window_in(w6, split)
    other_nodes = base[:6] + [_w(6, 5090, 5700, np.arange(801, 900))]
    assert not same_window_in(w6, other_nodes)
    other_end = base[:6] + [_w(6, 5090, 5710, np.arange(800, 900))]    # apex_out moved
    assert not same_window_in(w6, other_end)