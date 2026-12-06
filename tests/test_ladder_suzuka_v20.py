"""Suzuka W8 v20 registration (decisions 41-45): the B-* checks and V1-V14, judged per
world by ladder_w8.v20_judge; the slow-world forced K = 8 (decision 42 (c)); the C5.2.7
bound-contact print and the G0 QSS peaks. Fake values differ per world, and every
verdict branch has a case that flips it."""

from __future__ import annotations

import copy
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import ladder_w8 as lw                                            # noqa: E402

CAPS = (8.5, 4.0)
K = lw.MS_TO_KMH

# per set: lap [s], W8 reference peak phi [km/h], spread S [km/h], max v [km/h] per cap
# (8.5, 4); every check and every prediction of the world PASSES on these
FAST = {
    "r26":          dict(lap=(90.226, 91.912), phi=(337.7, 312.9), S=(12.0, 20.0), vm=(345.0, 340.0)),
    "r26_l_deploy": dict(lap=(90.300, 91.990), phi=(335.0, 310.0), S=(11.0, 19.0), vm=(360.0, 357.0)),
    "r26_l_ers":    dict(lap=(90.190, 91.880), phi=(339.0, 314.0), S=(12.5, 21.0), vm=(346.0, 341.0)),
    "r26_l_fuel":   dict(lap=(90.180, 91.870), phi=(339.2, 314.1), S=(12.2, 21.5), vm=(347.0, 342.0)),
    "r26_l_soc":    dict(lap=(90.150, 91.800), phi=(338.8, 314.5), S=(13.0, 22.0), vm=(345.5, 341.0)),
    "r27":          dict(lap=(89.900, 91.500), phi=(340.0, 315.0), S=(14.0, 25.0), vm=(362.0, 358.0)),
    "r27_a7":       dict(lap=(89.800, 91.400), phi=(342.0, 317.0), S=(15.0, 26.0), vm=(370.0, 365.0)),
    "r27_a5":       dict(lap=(90.100, 91.600), phi=(335.0, 310.0), S=(9.0, 24.0), vm=(340.0, 338.0)),
}
SLOW = {
    "r26":          dict(lap=(95.289, 97.320), phi=(290.4, 283.7), S=(10.0, 18.0), vm=(316.0, 312.0)),
    "r26_l_deploy": dict(lap=(95.370, 97.410), phi=(288.0, 281.0), S=(9.5, 17.0), vm=(309.0, 305.0)),
    "r26_l_ers":    dict(lap=(95.250, 97.290), phi=(291.5, 284.6), S=(10.5, 19.0), vm=(316.5, 312.5)),
    "r26_l_fuel":   dict(lap=(95.240, 97.270), phi=(291.2, 284.9), S=(10.2, 19.5), vm=(317.0, 313.0)),
    "r26_l_soc":    dict(lap=(95.200, 97.200), phi=(291.6, 285.0), S=(11.0, 20.0), vm=(316.0, 312.0)),
    "r27":          dict(lap=(95.000, 97.000), phi=(293.0, 286.0), S=(12.0, 21.0), vm=(312.0, 309.0)),
    "r27_a7":       dict(lap=(94.900, 96.900), phi=(295.0, 288.0), S=(13.0, 22.0), vm=(322.0, 318.0)),
    "r27_a5":       dict(lap=(95.050, 97.020), phi=(292.0, 286.2), S=(11.5, 21.5), vm=(308.0, 306.0)),
}
# G0 QSS peaks (grid_preflight run record) [km/h]
QSS = {"fast": dict(r26=349.0, r26_l_deploy=365.2, r26_l_ers=349.0, r26_l_fuel=349.8,
                    r26_l_soc=349.0, r27=368.4, r27_a7=380.5, r27_a5=341.3),
       "slow": dict(r26=317.2, r26_l_deploy=309.9, r26_l_ers=320.7, r26_l_fuel=319.9,
                    r26_l_soc=317.2, r27=312.7, r27_a7=323.4, r27_a5=308.4)}


def _case(world, table=None, qss=None):
    tab = copy.deepcopy(table or (FAST if world == "fast" else SLOW))
    rows, sets = {}, {}
    for st, d in tab.items():
        row = dict(ref={}, S={}, phi={}, complete=True)
        refs = {}
        for i, c in enumerate(CAPS):
            row["ref"][c] = dict(start="base", lap=d["lap"][i], phi=d["phi"][i] / K)
            row["S"][c] = d["S"][i]
            row["phi"][(c, "max")] = (d["phi"][i] + d["S"][i] / 2) / K
            row["phi"][(c, "min")] = (d["phi"][i] - d["S"][i] / 2) / K
            vm = d["vm"][i]
            refs[c] = {"base": dict(v_max=np.nan if vm is None else vm / K,
                                    bound=dict(m_dep=120.0, m_harv=228.0))}
        rows[st] = row
        sets[st] = dict(refs=refs)
    q = QSS[world] if qss is None else qss
    inp = dict(caps_ref=CAPS, sets=sets, qss_peak={k: v / K for k, v in q.items()},
               force_k8=world == "slow")
    return dict(rows=rows), inp


def _judge(world, table=None, qss=None):
    res, inp = _case(world, table, qss)
    return lw.v20_judge(res, inp, world)


def _edit(world, st, field, i, value):
    tab = copy.deepcopy(FAST if world == "fast" else SLOW)
    vals = list(tab[st][field])
    vals[i] = value
    tab[st][field] = tuple(vals)
    return tab


# --------------------------------------------------------------- all PASS -----
@pytest.mark.parametrize("world", ["fast", "slow"])
def test_all_pass_and_keys_per_world(world):
    checks, preds, info = _judge(world)
    assert checks and all(v is True for v in checks.values()), checks
    assert preds and all(v is True for v in preds.values()), preds
    common = {f"V{n}[{world}]" for n in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11)}
    only = {"fast": {"V12[fast]", "V14[fast]"}, "slow": {"V1[slow]", "V13[slow]"}}
    assert set(preds) == common | only[world]
    pairs = {"ers", "fuel", "soc", "a7", "a5"} | ({"dep"} if world == "slow" else set())
    assert set(checks) == {f"B-{p}[{world}]" for p in pairs} | {f"B-qss[{world}]"}
    assert f"V9[{world}]" in info and f"B-qss[{world}]" in info


def test_registered_constants():
    assert lw.FORCE_K8["suzuka"] == ("slow",)
    assert lw.NEST_GAP_S == 0.005 and lw.V14_KMH == 355.0
    assert lw.V14_SETS == ("r26_l_deploy", "r27", "r27_a7")
    assert lw.NEST_PAIRS["dep"] == ("r26", "r26_l_deploy", ("slow",))
    assert lw.NEST_PAIRS["a5"][:2] == ("r27", "r27_a5")
    assert lw.NEST_PAIRS["a7"][:2] == ("r27_a7", "r27")
    for name in ("ers", "fuel", "soc"):
        assert lw.NEST_PAIRS[name][1] == "r26"


# ------------------------------------------------------- nested pairs ---------
PAIR_PRED = {"dep": "V1", "ers": "V3", "fuel": "V5", "soc": "V7", "a5": "V11"}


@pytest.mark.parametrize("name", ["dep", "ers", "fuel", "soc", "a7", "a5"])
@pytest.mark.parametrize("world", ["fast", "slow"])
@pytest.mark.parametrize("cap_i", [0, 1])
def test_nested_pair_check_and_prediction(name, world, cap_i):
    sup, sub, worlds = lw.NEST_PAIRS[name]
    if world not in worlds:
        checks, _, _ = _judge(world)
        assert f"B-{name}[{world}]" not in checks
        return
    tab0 = FAST if world == "fast" else SLOW
    base = tab0[sub]["lap"][cap_i]
    pk = PAIR_PRED.get(name, "V10")
    # wrong way by 6 ms: check FAIL and the lap prediction MISSED
    checks, preds, _ = _judge(world, _edit(world, sup, "lap", cap_i, base + 0.006))
    assert checks[f"B-{name}[{world}]"] is False
    assert preds[f"{pk}[{world}]"] is False
    # wrong way by 4 ms: inside the noise margin -> check PASS, prediction MISSED
    checks, preds, _ = _judge(world, _edit(world, sup, "lap", cap_i, base + 0.004))
    assert checks[f"B-{name}[{world}]"] is True
    assert preds[f"{pk}[{world}]"] is False
    # right way by only 4 ms: check PASS, prediction MISSED
    checks, preds, _ = _judge(world, _edit(world, sup, "lap", cap_i, base - 0.004))
    assert checks[f"B-{name}[{world}]"] is True
    assert preds[f"{pk}[{world}]"] is False
    # right way by 6 ms: both PASS
    checks, preds, _ = _judge(world, _edit(world, sup, "lap", cap_i, base - 0.006))
    assert checks[f"B-{name}[{world}]"] is True
    assert preds[f"{pk}[{world}]"] is True


# ---------------------------------------------------------- phi predictions ---
@pytest.mark.parametrize("key, st, sign", [("V2", "r26_l_deploy", -1),
                                           ("V4", "r26_l_ers", +1),
                                           ("V6", "r26_l_fuel", +1),
                                           ("V8", "r26_l_soc", +1)])
@pytest.mark.parametrize("world", ["fast", "slow"])
@pytest.mark.parametrize("cap_i", [0, 1])
def test_rung_phi_predictions(key, st, sign, world, cap_i):
    tab0 = FAST if world == "fast" else SLOW
    p26 = tab0["r26"]["phi"][cap_i]
    _, preds, _ = _judge(world, _edit(world, st, "phi", cap_i, p26 + sign * 0.5))
    assert preds[f"{key}[{world}]"] is False                 # below resolution
    _, preds, _ = _judge(world, _edit(world, st, "phi", cap_i, p26 - sign * 2.0))
    assert preds[f"{key}[{world}]"] is False                 # wrong direction
    _, preds, _ = _judge(world, _edit(world, st, "phi", cap_i, p26 + sign * 0.7))
    assert preds[f"{key}[{world}]"] is True


# ------------------------------------------------------------------ V9 --------
@pytest.mark.parametrize("world", ["fast", "slow"])
def test_v9_spread(world):
    tab0 = FAST if world == "fast" else SLOW
    s26 = tab0["r26"]["S"][1]
    _, p, _ = _judge(world, _edit(world, "r27", "S", 1, s26 + 1.0))
    assert p[f"V9[{world}]"] is False
    _, p, _ = _judge(world, _edit(world, "r27", "S", 1, s26 - 5.0))
    assert p[f"V9[{world}]"] is False
    _, p, _ = _judge(world, _edit(world, "r27", "S", 1, s26 + 1.3))
    assert p[f"V9[{world}]"] is True
    # V9 reads the 4 MJ spread, not 8.5
    _, p, _ = _judge(world, _edit(world, "r27", "S", 0, tab0["r26"]["S"][0] - 5.0))
    assert p[f"V9[{world}]"] is True
    res, inp = _case(world)
    res["rows"]["r27"]["complete"] = False
    _, p, _ = lw.v20_judge(res, inp, world)
    assert p[f"V9[{world}]"] is None


# ------------------------------------------------------------- brackets -------
@pytest.mark.parametrize("world", ["fast", "slow"])
def test_v10_needs_lap_and_phi(world):
    tab0 = FAST if world == "fast" else SLOW
    p27 = tab0["r27"]["phi"][1]
    _, p, _ = _judge(world, _edit(world, "r27_a7", "phi", 1, p27 + 0.5))
    assert p[f"V10[{world}]"] is False                        # lap fine, phi not
    l27 = tab0["r27"]["lap"][0]
    _, p, _ = _judge(world, _edit(world, "r27_a7", "lap", 0, l27 - 0.004))
    assert p[f"V10[{world}]"] is False                        # phi fine, lap not


def test_v12_fast():
    for i in (0, 1):
        p27 = FAST["r27"]["phi"][i]
        _, p, _ = _judge("fast", _edit("fast", "r27_a5", "phi", i, p27 - 0.5))
        assert p["V12[fast]"] is False
        _, p, _ = _judge("fast", _edit("fast", "r27_a5", "phi", i, p27 + 1.0))
        assert p["V12[fast]"] is False


def test_v13_slow():
    s27, p27 = SLOW["r27"]["S"][1], SLOW["r27"]["phi"][1]
    _, p, _ = _judge("slow", _edit("slow", "r27_a5", "S", 1, s27 + 1.3))
    assert p["V13[slow]"] is False
    _, p, _ = _judge("slow", _edit("slow", "r27_a5", "S", 1, s27 - 1.3))
    assert p["V13[slow]"] is False
    _, p, _ = _judge("slow", _edit("slow", "r27_a5", "phi", 1, p27 - 0.7))
    assert p["V13[slow]"] is False
    _, p, _ = _judge("slow", _edit("slow", "r27_a5", "phi", 1, p27 + 0.7))
    assert p["V13[slow]"] is False
    # judged at 4 MJ only
    _, p, info = _judge("slow", _edit("slow", "r27_a5", "S", 0, 0.5))
    assert p["V13[slow]"] is True
    assert "max side" in info["V13[slow]"]


@pytest.mark.parametrize("st", ["r26_l_deploy", "r27", "r27_a7"])
@pytest.mark.parametrize("cap_i", [0, 1])
def test_v14_fast(st, cap_i):
    _, p, _ = _judge("fast", _edit("fast", st, "vm", cap_i, 354.9))
    assert p["V14[fast]"] is False
    _, p, _ = _judge("fast", _edit("fast", st, "vm", cap_i, None))
    assert p["V14[fast]"] is None
    # a set outside V14 below 355 changes nothing
    _, p, _ = _judge("fast", _edit("fast", "r27_a5", "vm", cap_i, 330.0))
    assert p["V14[fast]"] is True


# ---------------------------------------------------------------- B-qss -------
@pytest.mark.parametrize("world", ["fast", "slow"])
def test_b_qss(world):
    tab0 = FAST if world == "fast" else SLOW
    for st in ("r26", "r27_a7"):
        q = QSS[world][st]
        c, _, _ = _judge(world, _edit(world, st, "vm", 1, q + 0.7))
        assert c[f"B-qss[{world}]"] is False
        c, _, _ = _judge(world, _edit(world, st, "vm", 1, q + 0.5))
        assert c[f"B-qss[{world}]"] is True
    q = dict(QSS[world])
    q.pop("r27")
    c, _, _ = _judge(world, qss=q)
    assert c[f"B-qss[{world}]"] is None
    c, _, _ = _judge(world, qss={})
    assert c[f"B-qss[{world}]"] is None
    assert tab0["r26"]["vm"][0] <= QSS[world]["r26"]


# -------------------------------------------------------- missing rows --------
def test_missing_set_gives_na():
    res, inp = _case("fast")
    del res["rows"]["r26_l_fuel"]
    c, p, _ = lw.v20_judge(res, inp, "fast")
    assert c["B-fuel[fast]"] is None and p["V5[fast]"] is None and p["V6[fast]"] is None
    assert p["V3[fast]"] is True                       # other rungs still judged


# ------------------------------------------------------- forced K = 8 ---------
def test_force_k8_context():
    old = (lw.CIRCUIT, lw.WORLD)
    try:
        lw.CIRCUIT, lw.WORLD = "suzuka", "slow"
        assert lw.force_k8()
        lw.WORLD = "fast"
        assert not lw.force_k8()
        lw.CIRCUIT, lw.WORLD = "monza", "slow"         # decision 48 (b)
        assert lw.force_k8()
        lw.WORLD = "fast"
        assert not lw.force_k8()
    finally:
        lw.CIRCUIT, lw.WORLD = old


def test_starts_used_forced():
    tight = {"base": 97.347, "pert": 97.347, "pert1": 97.349}
    need, esc = lw.starts_used(tight, set(tight))
    assert need == lw.STARTS_K3 and not esc            # the gate cannot see the basin
    need, esc = lw.starts_used(tight, set(tight), force=True)
    assert need == lw.STARTS_K8 and esc
    need, esc = lw.starts_used({}, set(), force=True)  # empty folder: all 8 planned
    assert need == lw.STARTS_K8


def _lite(lap):
    return dict(failed=False, success=True, form_ok=True, eps_final=0.18,
                eps_nominal=0.18, lap=lap, j_reg=lap, phi_w8=80.0)


def test_analyse_l1_under_forced_k8():
    """R26 slow noise-floor laps: K = 3 -> base (97.347); forced K = 8 -> pert6."""
    laps = {"base": 97.347, "pert": 97.3471, "pert1": 97.349, "pert2": 97.323,
            "pert3": 97.345, "pert4": 97.343, "pert5": 97.349, "pert6": 97.320}

    def inp(starts, force):
        refs = {c: {k: _lite(laps[k]) for k in starts} for c in CAPS}
        return dict(caps_ref=CAPS, dT=0.0249, w8_nodes=np.arange(3), published={},
                    sets={"r26": dict(caps=CAPS, refs=refs, env={})}, force_k8=force)

    r = lw.analyse(inp(lw.STARTS_K3, False))
    assert r["checks"]["L1"][0] and r["rows"]["r26"]["ref"][4.0]["start"] == "base"
    r = lw.analyse(inp(lw.STARTS_K3, True))
    assert not r["checks"]["L1"][0]                    # 5 starts still missing
    r = lw.analyse(inp(lw.STARTS_K8, True))
    assert r["checks"]["L1"][0] and r["rows"]["r26"]["ref"][4.0]["start"] == "pert6"
    r = lw.analyse(inp(lw.STARTS_K8, False))           # unforced: K = 3 rule stands
    assert r["rows"]["r26"]["ref"][4.0]["start"] == "base"


# ------------------------------------------------------ I/O helpers -----------
def test_bound_metres():
    s = np.arange(0.0, 61.0, 6.0)                       # 10 nodes + periodic duplicate
    p_k = np.zeros(11)
    p_k[[2, 3]] = -350.0
    p_k[5] = 349.9
    p_k[6] = 349.0                                      # outside 0.1 %
    p_k[10] = -350.0                                    # periodic duplicate: dropped
    b = lw.bound_metres(dict(s=s, p_k=p_k), 350.0)
    assert b == dict(m_dep=6.0, m_harv=12.0)
    assert lw.bound_metres(dict(s=s), 350.0) is None


def test_load_qss_peaks(monkeypatch):
    import grid_preflight as gp
    saved = dict(sets=np.array(["r26", "r27"]), worlds=np.array(["fast", "slow"]),
                 peak=np.array([[96.9, 88.1], [102.3, 86.9]]))
    monkeypatch.setattr(gp, "load_saved", lambda key: saved if key == "suzuka" else None)
    old = (lw.CIRCUIT, lw.WORLD)
    try:
        lw.CIRCUIT, lw.WORLD = "suzuka", "slow"
        assert lw.load_qss_peaks() == {"r26": 88.1, "r27": 86.9}
        lw.WORLD = "fast"
        assert lw.load_qss_peaks() == {"r26": 96.9, "r27": 102.3}
        lw.WORLD = None
        assert lw.load_qss_peaks() == {}
        lw.CIRCUIT, lw.WORLD = "monza", "fast"
        assert lw.load_qss_peaks() == {}
    finally:
        lw.CIRCUIT, lw.WORLD = old


def test_print_v20_smoke(capsys):
    old = (lw.CIRCUIT, lw.WORLD, lw.WINDOW)
    try:
        for world in ("fast", "slow"):
            lw.CIRCUIT, lw.WORLD, lw.WINDOW = "suzuka", world, 8
            res, inp = _case(world)
            lw.print_v20(res, inp, gate=True)
            out = capsys.readouterr().out
            assert f"V9[{world}]: PASS" in out
            assert ("REFERENCE-SENSITIVE" in out) == (world == "slow")
            assert ("5 ms gate redundant" in out) == (world == "slow")
            lw.print_v20(res, inp, gate=False)
            out = capsys.readouterr().out
            assert "withheld" in out and f"B-a5[{world}]: PASS" in out
    finally:
        lw.CIRCUIT, lw.WORLD, lw.WINDOW = old