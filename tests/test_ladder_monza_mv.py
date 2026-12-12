"""Monza W6 v20 registration (decisions 47-50): the B-a5 / B-qss checks and MV1-MV8,
judged per world by ladder_w8.monza_v20_judge; the slow-world forced K = 8; printed for comparison only; the pre-registered wref repair
in ladder_w8_wref.py. Fake values differ per world, and every
verdict branch has a case that flips it."""

from __future__ import annotations

import copy
import sys
import types
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import ladder_w8 as lw                                            # noqa: E402
import ladder_w8_wref as wr                                       # noqa: E402

CAPS = (8.5, 4.0)
K = lw.MS_TO_KMH

# per set: lap [s], W6 reference peak phi [km/h], spread S [km/h], max v [km/h] per cap
# (8.5, 4); every check and every prediction of the world PASSES on these
FAST = {
    "r26":    dict(lap=(73.800, 74.300), phi=(353.0, 340.0), S=(3.0, 8.0), vm=(353.5, 345.0)),
    "r27":    dict(lap=(72.700, 73.700), phi=(399.0, 360.0), S=(10.0, 27.0), vm=(399.6, 380.0)),
    "r27_a5": dict(lap=(73.900, 73.900), phi=(347.0, 344.0), S=(2.0, 2.2), vm=(347.0, 346.0)),
}
SLOW = {
    "r26":    dict(lap=(82.294, 83.200), phi=(340.0, 330.0), S=(6.0, 15.0), vm=(342.0, 335.0)),
    "r27":    dict(lap=(81.500, 82.600), phi=(348.0, 336.0), S=(9.0, 28.0), vm=(349.5, 340.0)),
    "r27_a5": dict(lap=(81.900, 82.700), phi=(327.0, 325.0), S=(4.0, 6.0), vm=(327.5, 326.0)),
}
# v20 G0 QSS peaks, Monza (grid_preflight run record) [km/h]
QSS = {"fast": dict(r26=353.5, r27=406.6, r27_a5=347.4),
       "slow": dict(r26=342.3, r27=349.8, r27_a5=327.8)}


def _case(world, table=None):
    tab = copy.deepcopy(table or (FAST if world == "fast" else SLOW))
    rows, sets = {}, {}
    for st, d in tab.items():
        row = dict(ref={}, S={}, phi={}, complete=True, R=d["S"][1] / d["S"][0],
                   starts={})
        refs = {}
        for i, c in enumerate(CAPS):
            row["ref"][c] = dict(start="base", lap=d["lap"][i], phi=d["phi"][i] / K)
            row["S"][c] = d["S"][i]
            row["phi"][(c, "max")] = (d["phi"][i] + d["S"][i] / 2) / K
            row["phi"][(c, "min")] = (d["phi"][i] - d["S"][i] / 2) / K
            row["starts"][c] = [("base", d["lap"][i])]
            vm = d["vm"][i]
            refs[c] = {"base": dict(v_max=np.nan if vm is None else vm / K,
                                    bound=dict(m_dep=300.0, m_harv=200.0), shadow=0.0)}
        rows[st] = row
        sets[st] = dict(refs=refs)
    inp = dict(caps_ref=CAPS, sets=sets,
               qss_peak={k: v / K for k, v in QSS[world].items()},
               force_k8=world == "slow")
    return dict(rows=rows), inp


def _judge(world, table=None):
    res, inp = _case(world, table)
    return lw.monza_v20_judge(res, inp, world)


def _edit(world, st, field, i, value):
    tab = copy.deepcopy(FAST if world == "fast" else SLOW)
    vals = list(tab[st][field])
    vals[i] = value
    tab[st][field] = tuple(vals)
    return tab


# ------------------------------------------------------- registration ---------
def test_registered_constants():
    assert lw.MV_SETS == ("r26", "r27", "r27_a5")
    assert lw.MV8_KMH == 355.0
    assert {k: lw.FORCE_K8[k] for k in ("suzuka", "monza")} == {"suzuka": ("slow",),
                                                              "monza": ("slow",)}
    assert set(lw.FORCE_K8) == {"suzuka", "monza", "melbourne"}   # decision 81 (c)
    assert lw.NEST_PAIRS["a5"][:2] == ("r27", "r27_a5")
    for w in ("fast", "slow"):
        for c in CAPS:
            assert lw.EXTRA_STARTS[("monza", w, "r27", c)] == ("wref",)
    assert ("monza", "slow", "r27_a5", 4.0) not in lw.EXTRA_STARTS


@pytest.mark.parametrize("world", ["fast", "slow"])
def test_all_pass_and_keys_per_world(world):
    checks, preds, info = _judge(world)
    assert set(checks) == {f"B-a5[{world}]", f"B-qss[{world}]"}
    assert all(v is True for v in checks.values()), checks
    keys = {f"MV{n}[{world}]" for n in (1, 2, 4, 5, 6, 7)}
    assert set(preds) == keys | ({"MV3[fast]", "MV8[fast]"} if world == "fast" else set())
    assert all(v is True for v in preds.values()), preds
    assert set(preds) <= set(info) and set(checks) <= set(info)


# --------------------------------------------------- checks and flips ---------
@pytest.mark.parametrize("world", ["fast", "slow"])
@pytest.mark.parametrize("cap_i", [0, 1])
def test_b_a5_edge(world, cap_i):
    tab = FAST if world == "fast" else SLOW
    a5 = tab["r27_a5"]["lap"][cap_i]
    ok = _edit(world, "r27", "lap", cap_i, a5 + 0.005)     # r27 slower by 5 ms: ok
    assert _judge(world, ok)[0][f"B-a5[{world}]"] is True
    bad = _edit(world, "r27", "lap", cap_i, a5 + 0.0051)
    c, p, _ = _judge(world, bad)
    assert c[f"B-a5[{world}]"] is False
    assert p[f"MV7[{world}]"] is False                      # the size needs > +5 ms


@pytest.mark.parametrize("world", ["fast", "slow"])
def test_b_qss_flip(world):
    tab = _edit(world, "r27", "vm", 1, QSS[world]["r27"] + 0.61)
    c, _, info = _judge(world, tab)
    assert c[f"B-qss[{world}]"] is False and "r27 4 MJ" in info[f"B-qss[{world}]"]


FLIPS = [  # (key, set, field, cap index, value) -> that prediction MISSED
    ("MV1", "r27", "lap", 0, None),           # r27 lap = r26 lap + 0 at 8.5 (filled below)
    ("MV1", "r27", "lap", 1, None),
    ("MV2", "r27", "phi", 0, None),
    ("MV2", "r27", "phi", 1, None),
    ("MV3", "r27_a5", "phi", 0, None),
    ("MV4", "r27", "S", 1, None),
    ("MV5", "r27_a5", "S", 1, None),
    ("MV6", "r27_a5", "lap", 1, None),
    ("MV7", "r27_a5", "lap", 0, None),
    ("MV7", "r27_a5", "lap", 1, None),
]


def _at_margin(world, key, st, field, i):
    """The value that sits on the registered margin."""
    t = FAST if world == "fast" else SLOW
    r26, r27 = t["r26"], t["r27"]
    if key == "MV1":
        return r26["lap"][i] - 0.005
    if key == "MV2":
        return r26["phi"][i] + lw.RES_PHI_KMH
    if key == "MV3":
        return r26["phi"][i] - lw.RES_PHI_KMH
    if key == "MV4":
        return r26["S"][i] + lw.RES_S_KMH
    if key == "MV5":
        return r26["S"][i] - lw.RES_S_KMH
    if key == "MV6":
        return r26["lap"][i] - 0.005
    if key == "MV7":
        return r27["lap"][i] + 0.005
    raise KeyError(key)


@pytest.mark.parametrize("world", ["fast", "slow"])
@pytest.mark.parametrize("key, st, field, i, _v", FLIPS)
def test_prediction_flips_on_its_margin(world, key, st, field, i, _v):
    if world == "slow" and (key == "MV3" or (key == "MV2" and i == 0)):
        pytest.skip("not judged in the slow world (decision 50 amendment)")
    v = _at_margin(world, key, st, field, i)
    eps = 1e-6 if field == "lap" else 1e-3                # 1 us / 0.001 km/h
    sign = {"MV1": -1, "MV2": 1, "MV3": -1, "MV4": 1, "MV5": -1, "MV6": -1, "MV7": 1}[key]
    _, p, _ = _judge(world, _edit(world, st, field, i, v - sign * eps))
    assert p[f"{key}[{world}]"] is False                 # just short of the margin
    _, p, _ = _judge(world, _edit(world, st, field, i, v + sign * eps))
    assert p[f"{key}[{world}]"] is True                  # just past it


@pytest.mark.parametrize("world", ["fast", "slow"])
def test_mv6_high_cap_printed_not_judged(world):
    t = FAST if world == "fast" else SLOW
    tab = _edit(world, "r27_a5", "lap", 0, t["r26"]["lap"][0] + 1.0)   # a5 slower at 8.5
    _, p, info = _judge(world, tab)
    assert p[f"MV6[{world}]"] is True and "printed only" in info[f"MV6[{world}]"]


def test_amendment_slow_high_cap_peaks_printed_only():
    """Decision 50 amendment: no slow-world verdict rests on an 8.5 MJ reference peak."""
    tab = _edit("slow", "r27", "phi", 0, SLOW["r26"]["phi"][0] - 5.0)   # r27 below r26
    _, p, info = _judge("slow", tab)
    assert p["MV2[slow]"] is True and "8.5 MJ printed only" in info["MV2[slow]"]
    tab = _edit("slow", "r27_a5", "phi", 0, SLOW["r26"]["phi"][0] + 5.0)
    _, p, info = _judge("slow", tab)
    assert "MV3[slow]" not in p and "printed only" in info["phi a5 - r26 [slow]"]
    tab = _edit("slow", "r27", "phi", 1, SLOW["r26"]["phi"][1])          # 4 MJ judged
    assert _judge("slow", tab)[1]["MV2[slow]"] is False


def test_mv3_low_cap_not_judged():
    tab = _edit("fast", "r27_a5", "phi", 1, 400.0)         # a5 above r26 at 4 MJ
    assert _judge("fast", tab)[1]["MV3[fast]"] is True


def test_mv8_fast_only_and_edge():
    assert "MV8[slow]" not in _judge("slow")[1]
    tab = _edit("fast", "r27", "vm", 0, 355.0)
    assert _judge("fast", tab)[1]["MV8[fast]"] is False
    tab = _edit("fast", "r27", "vm", 0, 355.1)
    assert _judge("fast", tab)[1]["MV8[fast]"] is True
    tab = _edit("fast", "r27", "vm", 1, 300.0)             # 4 MJ is printed only
    assert _judge("fast", tab)[1]["MV8[fast]"] is True
    tab = _edit("fast", "r27", "vm", 0, None)
    assert _judge("fast", tab)[1]["MV8[fast]"] is None


def test_missing_a5_gives_na():
    res, inp = _case("fast")
    del res["rows"]["r27_a5"]
    c, p, _ = lw.monza_v20_judge(res, inp, "fast")
    assert c["B-a5[fast]"] is None
    for k in ("MV3", "MV5", "MV6", "MV7"):
        assert p[f"{k}[fast]"] is None
    assert p["MV1[fast]"] is True and p["MV4[fast]"] is True


def test_incomplete_row_spreads_na():
    res, inp = _case("slow")
    res["rows"]["r26"]["complete"] = False
    p = lw.monza_v20_judge(res, inp, "slow")[1]
    assert p["MV4[slow]"] is None and p["MV5[slow]"] is None
    assert p["MV1[slow]"] is True                          # references still judged


# --------------------------------------------------- forced K = 8 -------------
def test_force_k8_monza():
    old = (lw.CIRCUIT, lw.WORLD)
    try:
        lw.CIRCUIT, lw.WORLD = "monza", "slow"
        assert lw.force_k8()
        lw.WORLD = "fast"
        assert not lw.force_k8()
    finally:
        lw.CIRCUIT, lw.WORLD = old


def test_cap_check_basins_need_forced_k8():
    """The v20 cap check laps: the gate sees pert / pert1 agree and would stop at K = 3."""
    k3 = {"base": 82.379, "pert": 82.294, "pert1": 82.294}
    assert lw.starts_used(k3, set(k3)) == (lw.STARTS_K3, False)
    assert lw.starts_used(k3, set(k3), force=True) == (lw.STARTS_K8, True)


def test_monza_ref_starts_include_wref():
    old = (lw.CIRCUIT, lw.WORLD)
    try:
        for w in ("fast", "slow"):
            lw.CIRCUIT, lw.WORLD = "monza", w
            assert lw.ref_starts("r27", 4.0) == lw.STARTS_K8 + ("wref",)
            assert lw.ref_starts("r27_a5", 4.0) == lw.STARTS_K8
            assert lw.ref_starts("r26", 8.5) == lw.STARTS_K8
    finally:
        lw.CIRCUIT, lw.WORLD = old


# --------------------------------------- summary and v19 comparison ----------
def test_world_summary_with_a5():
    res, inp = _case("fast")
    sm = lw.world_summary(res, inp)
    assert set(sm["S"]) == {"r26", "r27", "r27_a5"}
    assert abs(sm["phi_hi"]["r27_a5"] - 347.0) < 1e-9
    assert sm["shadow"]["r26"] == 0.0 and sm["caps"] == (8.5, 4.0)
    del res["rows"]["r27_a5"]
    sm = lw.world_summary(res, inp)
    assert "r27_a5" not in sm["S"] and "r26" in sm["S"]


def test_monza_comparison():
    summ = {w: lw.world_summary(*_case(w)) for w in ("fast", "slow")}
    p, _ = lw.monza_preds(summ)
    cmp_ = lw.monza_comparison(summ, p)
    assert set(cmp_) == {"MZ1[fast]", "MZ1[slow]", "MZ2[fast]", "MZ2[slow]", "MZ3",
                         "A5M1[fast]", "A5M1[slow]", "A5M2[fast]", "A5M2[slow]"}
    assert cmp_["A5M1[fast]"] is True                       # 347.0 <= 350
    assert cmp_["A5M2[fast]"] is False                      # a5 2.2 below r26 8.0
    summ["fast"]["phi_hi"]["r27_a5"] = 351.0
    summ["fast"]["S"]["r27_a5"][4.0] = 10.0                 # between r26 8 and r27 27
    cmp_ = lw.monza_comparison(summ, p)
    assert cmp_["A5M1[fast]"] is False and cmp_["A5M2[fast]"] is True
    summ["slow"]["complete"]["r27_a5"] = False
    assert lw.monza_comparison(summ, p)["A5M2[slow]"] is None


def test_print_v20_monza_smoke(capsys):
    old = (lw.CIRCUIT, lw.WORLD, lw.WINDOW)
    try:
        for world in ("fast", "slow"):
            lw.CIRCUIT, lw.WORLD, lw.WINDOW = "monza", world, 6
            res, inp = _case(world)
            lw.print_v20(res, inp, True, lw.monza_v20_judge)
            out = capsys.readouterr().out
            assert f"MV1[{world}]: PASS" in out and f"B-a5[{world}]: PASS" in out
            assert ("REFERENCE-SENSITIVE" in out) == (world == "slow")
            assert ("phi a5 - r26 [slow]:" in out) == (world == "slow")
            assert "decision 35" not in out
            lw.print_v20(res, inp, False, lw.monza_v20_judge)
            assert "withheld" in capsys.readouterr().out
    finally:
        lw.CIRCUIT, lw.WORLD, lw.WINDOW = old


# ------------------------------------------------- wref repair, Monza --------
def test_wref_cells():
    old = (lw.CIRCUIT, lw.WORLD, lw.WINDOW)
    try:
        wr.set_context("monza", "slow", 4.0)
        assert (wr.CIRCUIT, wr.WORLD, wr.WINDOW, wr.CAP) == ("monza", "slow", 6, 4.0)
        assert wr.SRC_START is None and wr.PRED == "W49" and wr.DECISION == "49 (b)"
        assert (lw.CIRCUIT, lw.WORLD, lw.WINDOW) == ("monza", "slow", 6)
        with pytest.raises(SystemExit):
            wr.set_context("monza", "slow", 5.0)
        wr.set_context()                                     # the decision 46 cell
        assert (wr.CIRCUIT, wr.WORLD, wr.CAP, wr.SRC_START, wr.PRED) == \
            ("suzuka", "slow", 8.5, "pert1", "W46")
    finally:
        lw.CIRCUIT, lw.WORLD, lw.WINDOW = old


def test_triggered_is_the_b_a5_failure():
    assert not wr.triggered(82.6049, 82.600)                # under 5 ms: check passed
    assert wr.triggered(82.6051, 82.600)


def _monza_env(monkeypatch, tmp_path, laps):
    monkeypatch.setattr(lw, "w8_window",
                        lambda: (types.SimpleNamespace(nodes=np.arange(3)), None))
    monkeypatch.setattr(wr, "lite_lap", lambda stem, start, nodes8: laps.get((stem, start)))
    monkeypatch.setattr(lw, "ref_file", lambda stem, cap, start: tmp_path / f"{stem}_{start}.npz")
    monkeypatch.setattr(lw, "ref_dir", lambda stem: tmp_path)
    monkeypatch.setattr(lw, "env_dir", lambda stem: tmp_path / "env")
    monkeypatch.setattr(lw, "env_file", lambda stem, cap, side, est:
                        tmp_path / "env" / f"{side}_r{cap:g}_{est}.npz")


def _k8(stem, base, step=0.01):
    return {(stem, k): base + step * i for i, k in enumerate(lw.STARTS_K8)}


def test_best_start_uses_the_ladder_rule(monkeypatch, tmp_path):
    laps = {**_k8("r27_a5", 82.700, step=0.001), ("r27_a5", "pert6"): 82.650}
    _monza_env(monkeypatch, tmp_path, laps)
    old = (lw.CIRCUIT, lw.WORLD, lw.WINDOW)
    try:
        wr.set_context("monza", "slow", 4.0)               # forced K = 8: pert6 counts
        assert wr.best_start("r27_a5", np.arange(3)) == ("pert6", 82.650)
        wr.set_context("monza", "fast", 4.0)               # K = 3, gate quiet: base
        assert wr.best_start("r27_a5", np.arange(3))[0] == "base"
    finally:
        lw.CIRCUIT, lw.WORLD, lw.WINDOW = old


def test_main_refuses_a_cell_that_passed(monkeypatch, tmp_path):
    laps = {**_k8("r27", 82.600), **_k8("r27_a5", 82.700)}   # r27 faster: B-a5 PASS
    _monza_env(monkeypatch, tmp_path, laps)
    import mesh_convergence as mc
    monkeypatch.setattr(mc, "setup", lambda *a: pytest.fail("no solve may start"))
    old = (lw.CIRCUIT, lw.WORLD, lw.WINDOW)
    try:
        with pytest.raises(SystemExit, match="did not fail"):
            wr.main(["--circuit", "monza", "--world", "slow", "--cap", "4"])
    finally:
        lw.CIRCUIT, lw.WORLD, lw.WINDOW = old


def test_main_repairs_a_failed_cell(monkeypatch, tmp_path, capsys):
    """B-a5 FAILED (r27 best 82.640 vs a5 best 82.600): one wref start warm from a5's
    best start, W49 judged, the cell's r27 envelopes archived to run1/."""
    laps = {**_k8("r27", 82.640), **_k8("r27_a5", 82.610), ("r27_a5", "pert3"): 82.600}
    _monza_env(monkeypatch, tmp_path, laps)
    import mesh_convergence as mc
    calls = []
    (tmp_path / "r27_a5_pert3.npz").write_bytes(b"")
    monkeypatch.setattr(np, "load", lambda f, allow_pickle=False:
                        {"lap": 0.0} if str(f).endswith("pert3.npz") else _real_load(f))
    monkeypatch.setattr(mc, "setup", lambda st, c, w: calls.append(("setup", st, c, w)) or {})

    def fake_solve(ctx, ds, cap, start, warm_src=None, warm_meta=None):
        calls.append(("solve", cap, start, warm_meta["warm_from"], warm_meta["decision"]))
        laps[("r27", "wref")] = 82.6004

    monkeypatch.setattr(mc, "solve_one", fake_solve)
    for side in lw.SIDES:
        for est in lw.ENV_STARTS:
            _env(tmp_path / "env" / f"{side}_r4_{est}.npz", "base")
    old = (lw.CIRCUIT, lw.WORLD, lw.WINDOW)
    try:
        wr.main(["--circuit", "monza", "--world", "slow", "--cap", "4"])
    finally:
        lw.CIRCUIT, lw.WORLD, lw.WINDOW = old
    out = capsys.readouterr().out
    assert calls == [("setup", "r27", "monza", "slow"),
                     ("solve", 4.0, "wref", "r27_a5 pert3", "49 (b)")]
    assert "W49: PASS" in out and "decision 49 (b)" in out
    assert "base 82.640 s -> wref 82.600 s" in out
    assert len(list((tmp_path / "env" / "run1").glob("*.npz"))) == 4


_real_load = np.load


def _env(path, ref_start):
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez(path, ref_start=ref_start, phi=80.0)