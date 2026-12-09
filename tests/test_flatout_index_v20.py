"""flatout_index v20 diag helpers (decisions 51-53) on a synthetic lap, no world setup.

12-node periodic straight-and-brake lap, h = 10 m, flat, kappa = 0 except one corner.
A fake geometry carries the same fields geometry() returns. Node 5 sits one node
before the brake nodes 6-7 with F_x = 0.98 F_avail (a pre-brake LIFT); its downstream
midpoint deploys at its cap. Node 2 is a mid-straight LIFT (no edge within 2 nodes).
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import flatout_index as fi  # noqa: E402
from stresstest.hazard import flatout as fo  # noqa: E402

M, MU, QL, G = 772.0, 1.657, 3.33, 9.81
ETA, C = 0.95, 0.97
PICE = 400e3
H = 10.0
N = 12


def cap_fn(v):
    """A steep cap: 300 kW to 80 m/s, 0 at 90 m/s (the r26-like taper)."""
    return np.interp(np.asarray(v, float), [0.0, 80.0, 90.0, 200.0], [300.0, 300.0, 0.0, 0.0])


def geo():
    s = np.arange(N + 1) * H
    kap = np.zeros(N + 1)
    return dict(s=s, kappa=kap, theta=np.zeros(N + 1), m=M, mu=MU, q_l=QL,
                p_ice_max=lambda v: np.full(np.shape(v), PICE), p_ceil=cap_fn,
                eta_dt=ETA, eff_corr=C,
                veh=dict(m_eff=M, q_d=0.48, c_rr=0.012, g=G))


def lap():
    v = np.array([70, 72, 74, 76, 78, 80, 75, 65, 60, 62, 65, 68], float)
    pk = cap_fn(v)
    pk[6:8] = -300.0
    fx = fo.drive_force_avail(v, PICE, pk, ETA, C)
    fx[6:8] = -30e3
    fx[5] *= 0.98                                   # pre-brake LIFT
    fx[2] *= 0.95                                   # mid-straight LIFT
    close = lambda a: np.append(a, a[0])
    v, pk, fx = close(v), close(pk), close(fx)
    vm = fo.midpoint_speed(v, fx, np.zeros(N + 1), H, m=M, **geo()["veh"], q_l=QL)
    p_km = cap_fn(vm)                               # every midpoint on its cap
    f_xm = 0.5 * (fx[:-1] + fx[1:])
    return dict(s=np.arange(N + 1) * H, v=v, f_x=fx, p_k=pk, f_xm=f_xm, p_km=p_km,
                lap=99.0)


def test_lift_nodes_finds_both_and_classifies_the_edge():
    rows = {r["k"]: r for r in fi.lift_nodes(lap(), geo())}
    assert set(rows) == {2, 5}
    assert rows[5]["kind"] == "B" and rows[5]["ahead"] == 1 and rows[5]["to_edge"] == 1
    assert rows[5]["on_cap"]
    assert rows[5]["fx_ratio"] == pytest.approx(0.98)
    d, g = lap(), geo()
    um = fo.midpoint_use(d["v"], d["f_x"], d["f_xm"], g["kappa"], g["theta"], H, m=M,
                         mu=MU, q_l=QL, **g["veh"])
    assert rows[5]["u_mid_b"] == pytest.approx(um[4])   # midpoint before node 5
    assert rows[5]["u_mid_a"] == pytest.approx(um[5])   # midpoint after node 5
    assert rows[5]["p_km"] == pytest.approx(d["p_km"][5])
    assert rows[2]["to_edge"] == 4                  # 4 nodes to the brake at 6
    assert [r["k"] for r in fi.pre_brake(list(rows.values()))] == [2, 5]


def test_on_cap_detects_a_midpoint_below_its_cap():
    d = lap()
    d["p_km"] = d["p_km"].copy()
    d["p_km"][5] -= 20.0                            # 20 kW short: beyond tol_p
    rows = {r["k"]: r for r in fi.lift_nodes(d, geo())}
    assert not rows[5]["on_cap"]
    assert rows[5]["p_km"] == pytest.approx(d["p_km"][5])  # 20 kW below its neighbours


def test_v1_under_decision_52():
    a = fi.lap_args(lap(), geo())
    kw = {k: v for k, v in a.items() if k != "s"}
    codes = fo.classify(**kw)
    ok, bad = fo.ramp_ok(codes, fi.N_RAMP)
    assert not ok and list(bad) == [2]              # node 5 excused, node 2 not
    floor = fo.ramp_floor(codes, a["s"], a["v"], fi.N_RAMP)
    assert 0.0 < floor < 1.0


def test_d51_compare_node_only_vs_midpoint():
    d = lap()
    sh, worst = fi.d51_compare(d, geo())
    assert worst == pytest.approx(0.0)               # no saturated midpoint
    assert sh["node"]["lift"] > 0.0


def test_downstream_edge_periodic():
    B, F = fo.BRAKE, fo.FLAT
    c = np.array([F, B, F, F, F])
    assert fi.downstream_edge(c, 3) == (3, "B")     # 4 -> 0 -> 1
    assert fi.downstream_edge(np.full(4, F), 0) == (4, "-")


def test_lap_args_rejects_a_mesh_mismatch():
    g = geo()
    g["s"] = g["s"] * 1.01
    with pytest.raises(ValueError):
        fi.lap_args(lap(), g)


def test_res_f_eff_takes_the_ramp_floor(monkeypatch):
    """Decision 53: RES_F_eff = max(RES_F, worst S1, worst free-lap ramp floor)."""
    d = lap()
    d.update(E=np.full(N + 1, 30.0), shadow=0.0)
    monkeypatch.setattr(fi, "index_sets", lambda: ("x",))
    monkeypatch.setattr(fi, "free_sets", lambda: ("x",))
    monkeypatch.setattr(fi, "ref_dir", lambda st: None)
    monkeypatch.setattr(fi, "ranked_laps", lambda folder, cap, **kw: ([("base", d)], ["base"], False))
    monkeypatch.setattr(fi, "free_ranked", lambda st: ([("base", d)], ["base"], False))
    monkeypatch.setattr(fi, "pending_free", lambda st: [])
    monkeypatch.setattr(fi, "warm_set", lambda st: False)
    g = dict(geo(), t3p=99.0)
    res = fi.analyse_context({"x": g})
    fl = res["free"]["x"]["floor"]
    assert fl > fo.RES_F                            # the synthetic ramp is a large share
    assert res["res_f_parts"]["floor"] == pytest.approx(fl)
    assert res["res_f"] == pytest.approx(max(fo.RES_F, res["res_f_parts"]["s1"], fl))
    lines = "\n".join(fi.judge(res))
    assert "C0m:" in lines and "ramp floor" in lines

# ---- decision 54 (b): the DB keys ----------------------------------------------
def _res(dtem, flat=None, lift=0.0):
    flat = flat or {}
    ref = {}
    for st in ("r26", "r27", "r27_a5", "r27_a7"):
        for cap in fi.CAPS:
            ref[(st, cap)] = {"sh": {"time": {"flat": flat.get((st, cap), 0.5),
                                              "lift": lift}}}
    return dict(res_f=0.02, ref=ref, dtem=dtem)


def _dtem(**d):
    """d: r26_85=..., r27_4=... -> {(set, cap): s}"""
    out = {}
    for k, v in d.items():
        st, cap = k.rsplit("_", 1)
        out[(st, 8.5 if cap == "85" else 4.0)] = v
    return out


def _line(lines, key):
    return next(x for x in lines if x.startswith(key))


def test_db2_sign_follows_the_registered_world():
    dt = _dtem(r26_85=1.0, r27_85=0.9, r26_4=1.0, r27_4=0.97)
    L = fi.db_lines(_res(dt), "suzuka", "fast")         # registered: r27 lower
    assert _line(L, "DB2[fast,8.5]").split()[1] == "PASS"       # -100 ms
    assert "MISSED" in _line(L, "DB2[fast,4]")                  # -30 ms: inside RES_T
    L = fi.db_lines(_res(dt), "monza", "fast")          # registered: r27 HIGHER
    assert "MISSED" in _line(L, "DB2[fast,8.5]")
    dt2 = _dtem(r26_85=1.0, r27_85=1.04)
    assert _line(fi.db_lines(_res(dt2), "monza", "fast"), "DB2[fast,8.5]").split()[1] == "PASS"


def test_db4_db5_and_missing_free_laps():
    dt = _dtem(r27_85=1.0, r27_a5_85=0.95, r27_a7_85=1.04, r27_4=1.0)
    L = fi.db_lines(_res(dt), "suzuka", "slow")
    assert _line(L, "DB4[slow,8.5]").split()[1] == "PASS"        # -50 ms
    assert _line(L, "DB5[slow,8.5]").split()[1] == "PASS"        # +40 ms
    assert "not judged" in _line(L, "DB4[slow,4]")
    assert "not judged" in _line(L, "DB2[slow,8.5]")             # no r26 free lap
    assert not any(x.startswith("DB5") for x in fi.db_lines(_res(dt), "monza", "slow"))
    dt = _dtem(r27_85=1.0, r27_a5_85=0.97, r27_a7_85=1.03)
    L = fi.db_lines(_res(dt), "suzuka", "slow")
    assert "MISSED" in _line(L, "DB4[slow,8.5]") and "MISSED" in _line(L, "DB5[slow,8.5]")


def test_db_measured_lines_and_v19_comparison():
    flat = {("r26", 8.5): 0.60, ("r27", 8.5): 0.605, ("r26", 4.0): 0.20, ("r27", 4.0): 0.30}
    L = fi.db_lines(_res({}, flat, lift=0.0), "monza", "fast")
    assert "below resolution" in _line(L, "DB3[8.5]")
    assert "below resolution" not in _line(L, "DB3[4]")
    assert _line(L, "DB1").endswith("0.000 %")
    i = L.index(next(x for x in L if "for comparison only" in x))
    assert all("v20 data" in x for x in L[i + 1:])               # held / did not hold
    assert not any("PASS" in x or "MISSED" in x for x in L[i + 1:])


# the registered basis, re-derived from the recorded lap times (ladder reports; T_3p
# from the setup lines of the v20 diag logs): a typo in DB_EST fails here
T_REF = {("suzuka", "fast"): {"r26": (90.226, 91.912), "r27": (90.012, 91.324),
                              "r27_a5": (90.375, 91.358), "r27_a7": (89.398, 91.039)},
         ("suzuka", "slow"): {"r26": (95.289, 97.320), "r27": (94.779, 96.447),
                              "r27_a5": (94.786, 96.447), "r27_a7": (94.318, 96.269)},
         ("monza", "fast"): {"r26": (73.800, 74.604), "r27": (72.711, 73.835),
                             "r27_a5": (73.961, 74.000)},
         ("monza", "slow"): {"r26": (82.294, 84.261), "r27": (81.446, 83.162),
                             "r27_a5": (81.734, 83.158)}}
T_3P = {("suzuka", "fast"): {"r26": 89.434, "r27": 89.678, "r27_a5": 90.314, "r27_a7": 88.324},
        ("suzuka", "slow"): {"r26": 92.962, "r27": 93.642, "r27_a5": 93.703, "r27_a7": 92.066},
        ("monza", "fast"): {"r26": 72.705, "r27": 71.241, "r27_a5": 73.816},
        ("monza", "slow"): {"r26": 79.198, "r27": 79.678, "r27_a5": 80.790}}


@pytest.mark.parametrize("cw", list(fi.DB_EST))
def test_db_est_is_the_registered_basis(cw):
    for i, cap in enumerate(fi.CAPS):
        e = {s: T_REF[cw][s][i] - T_3P[cw][s] for s in T_REF[cw]}
        d2, d4, d5 = fi.DB_EST[cw][cap]
        assert d2 == pytest.approx(e["r27"] - e["r26"], abs=1.5e-3)
        assert d4 == pytest.approx(e["r27_a5"] - e["r27"], abs=1.5e-3)
        if d5 is None:
            assert "r27_a7" not in e
        else:
            assert d5 == pytest.approx(e["r27_a7"] - e["r27"], abs=1.5e-3)
        assert np.sign(d2) == fi.DB2_SIGN[cw]                    # sign = estimate


def test_db_unregistered_context_says_so():
    L = fi.db_lines(_res({}), "suzuka", None)
    assert L == ["DB1-DB5: not registered for suzuka / None (decision 54)"]


# ---- decision 55 (b): R26 Monza free laps, protocol first, warm-start fallback ----
class _Disk:
    """In-memory free-lap folder: start -> lap dict ({'ok': bool, 'lap': s})."""
    def __init__(self, fail=()):
        self.laps, self.fail, self.calls = {}, set(fail), []

    def solve(self, ctx, ds, rcap, start, warm_src=None, warm_meta=None):
        self.calls.append((start, warm_src is not None))
        self.laps[start] = {"ok": start not in self.fail, "lap": 70.0 + len(self.calls)}


@pytest.fixture
def disk(monkeypatch):
    import types
    d = _Disk()
    monkeypatch.setattr(fi, "CIRCUIT", "monza")
    monkeypatch.setattr(fi, "WORLD", "fast")
    monkeypatch.setattr(fi, "free_dir", lambda st: st)
    monkeypatch.setattr(fi, "lap_file", lambda folder, cap, k: (folder, k))
    monkeypatch.setattr(fi, "_load", lambda f: d.laps.get(f[1]) if f[0] == "r26" else
                        {"ok": True, "lap": 70.0})
    monkeypatch.setattr(fi, "lap_ok", lambda x: x is not None and x["ok"])
    monkeypatch.setattr(fi, "free_sets", lambda: ("r26",))
    monkeypatch.setattr(fi, "geometry", lambda st: {"ctx": {"version": "v", "ers": 350.0}})
    monkeypatch.setattr(fi, "warm_source", lambda st: ({"E": 0}, {"warm_from_start": "pert",
                                                                   "warm_from_lap": 73.8}))
    mc = types.SimpleNamespace(solve_one=d.solve)
    monkeypatch.setitem(sys.modules, "mesh_convergence", mc)

    def ranked(folder, cap, starts=None):              # the real rule on our disk
        need = list(starts)
        ok = sorted((k for k in need if fi.lap_ok(d.laps.get(k))),
                    key=lambda k: d.laps[k]["lap"])
        return [(k, d.laps[k]) for k in ok], need, False
    monkeypatch.setattr(fi, "ranked_laps", ranked)
    return d


def test_protocol_success_needs_no_warm_start(disk, capsys):
    disk.fail = {"base"}
    assert fi.free_starts("r26") == ("base", "pert", "pert1")
    fi.run()
    assert "protocol starts failed" not in capsys.readouterr().out
    assert disk.calls == [("base", False), ("pert", False), ("pert1", False)]
    assert not fi.warm_set("r26")
    assert fi.pending_free("r26") == []                 # no escalation for a fallback set


def test_all_protocol_starts_fail_then_warm(disk):
    disk.fail = {"base", "pert", "pert1"}
    fi.run()
    assert disk.calls[:3] == [("base", False), ("pert", False), ("pert1", False)]
    assert disk.calls[3:] == [(k, True) for k in fi.WARM_STARTS]
    assert fi.warm_set("r26") and fi.free_starts("r26") == fi.WARM_STARTS
    assert fi.free_ranked("r26")[0][0][0] == "wref"


def test_resume_after_failed_protocol_goes_straight_to_warm(disk):
    disk.fail = {"base", "pert", "pert1"}
    for k in ("base", "pert", "pert1"):
        disk.solve(None, None, None, k)
    disk.calls.clear()
    fi.run()
    assert disk.calls == [(k, True) for k in fi.WARM_STARTS]


def test_partial_protocol_is_not_a_fallback(disk):
    disk.fail = {"base", "pert", "pert1"}
    disk.solve(None, None, None, "base")                # one failed, two not yet run
    assert not fi.proto_failed("r26")
    assert fi.pending_free("r26") == ["pert", "pert1"]


def test_suzuka_has_no_fallback_set(disk, monkeypatch):
    disk.fail = {"base", "pert", "pert1"}
    for k in ("base", "pert", "pert1"):
        disk.solve(None, None, None, k)
    monkeypatch.setattr(fi, "CIRCUIT", "suzuka")
    assert not fi.fallback_set("r26") and fi.free_starts("r26") is None
    assert not fi.warm_set("r26")                       # failed starts escalate there


def test_p55_line():
    assert fi.p55_line({"fast": {"r26": False}, "slow": {"r26": True}}).startswith("P55: PASS")
    assert "MISSED" in fi.p55_line({"fast": {"r26": False}, "slow": {"r26": False}})
    assert "not judged" in fi.p55_line({"fast": {"r26": True}, "slow": {}})


# ---- references follow the ladder's registered rule (decisions 42/46/48/49) -------
def _refdisk(monkeypatch, laps, circuit, world):
    monkeypatch.setattr(fi, "CIRCUIT", circuit)
    monkeypatch.setattr(fi, "WORLD", world)
    monkeypatch.setattr(fi, "ref_dir", lambda st: st)
    monkeypatch.setattr(fi, "lap_file", lambda folder, cap, k: k)
    monkeypatch.setattr(fi, "_load", lambda k: laps.get(k))
    monkeypatch.setattr(fi, "lap_ok", lambda d: d is not None and d["ok"])


def _laps(**kw):
    return {k: {"ok": v is not None, "lap": v if v is not None else 0.0} for k, v in kw.items()}


def test_slow_world_forces_k8(monkeypatch):
    # K = 3 within 5 ms (the gate would stop there) but pert6 is the true best
    laps = _laps(base=97.347, pert=97.348, pert1=97.349, pert2=97.40, pert3=97.40,
                 pert4=97.40, pert5=97.40, pert6=97.320)
    _refdisk(monkeypatch, laps, "suzuka", "slow")
    assert fi.ref_ranked("r26", 4.0)[0][0][0] == "pert6"
    _refdisk(monkeypatch, laps, "suzuka", "fast")          # fast: K = 3 + gate
    assert fi.ref_ranked("r26", 4.0)[0][0][0] == "base"


def test_extra_start_joins_only_where_registered_and_solved(monkeypatch):
    k8 = dict(base=94.83, pert=94.84, pert1=94.825, pert2=94.9, pert3=94.9, pert4=94.9,
              pert5=94.9, pert6=94.9)
    _refdisk(monkeypatch, _laps(**k8, wref=94.779), "suzuka", "slow")
    assert fi.ref_ranked("r27", 8.5)[0][0][0] == "wref"     # decision 46 cell
    assert fi.ref_ranked("r27", 4.0)[0][0][0] == "pert1"    # not registered at 4 MJ
    _refdisk(monkeypatch, _laps(**k8, wref=None), "suzuka", "slow")
    assert fi.ref_ranked("r27", 8.5)[0][0][0] == "pert1"    # failed extra: ignored


# ---- decision 56 (b): Suzuka fast r27_a5 free lap, warm-start fallback ------------
def test_suzuka_a5_falls_back_after_failed_protocol(disk, monkeypatch):
    monkeypatch.setattr(fi, "CIRCUIT", "suzuka")
    monkeypatch.setattr(fi, "free_dir", lambda st: "r26")   # reuse the disk fixture
    disk.fail = {"base", "pert", "pert1"}
    for k in ("base", "pert", "pert1"):
        disk.solve(None, None, None, k)
    assert fi.fallback_set("r27_a5") and fi.warm_set("r27_a5")
    assert fi.free_starts("r27_a5") == fi.WARM_STARTS


def test_suzuka_a5_protocol_success_unchanged(disk, monkeypatch):
    monkeypatch.setattr(fi, "CIRCUIT", "suzuka")
    monkeypatch.setattr(fi, "free_dir", lambda st: "r26")
    for k in ("base", "pert", "pert1"):
        disk.solve(None, None, None, k)
    assert not fi.warm_set("r27_a5")
    assert fi.free_starts("r27_a5") == ("base", "pert", "pert1")


def test_w56_lines():
    res = dict(warm={"r27_a5": True}, free={"r27_a5": {"lap": 89.87}})
    assert fi.w56_lines(res, "suzuka", "fast")[0].startswith("W56: PASS")
    res["free"]["r27_a5"]["lap"] = 89.90
    assert "MISSED" in fi.w56_lines(res, "suzuka", "fast")[0]
    assert "no warm start solved" in fi.w56_lines(dict(warm={"r27_a5": True}, free={}),
                                                   "suzuka", "fast")[0]
    assert fi.w56_lines(dict(warm={}, free={}), "suzuka", "fast")[0].startswith(
        "W56: not judged")
    res["free"]["r27_a5"]["lap"] = 89.78                 # 60 ms BELOW the band
    assert "MISSED" in fi.w56_lines(res, "suzuka", "fast")[0]
    assert fi.w56_lines(res, "suzuka", "slow") == []
    assert fi.w56_lines(res, "monza", "fast") == []


# ---- decision 57 (a): what V1 does not excuse ------------------------------------
def test_v1_nodes_lists_class_gap_and_slope(monkeypatch):
    d = lap()
    d["p_k"] = d["p_k"].copy()
    d["p_k"][3] -= 50.0                       # node 3: 3 nodes from the brake, 50 kW short
    d["f_x"] = d["f_x"].copy()
    d["f_x"][3] = fo.drive_force_avail(d["v"][3], PICE, d["p_k"][3], ETA, C)
    monkeypatch.setattr(fi, "SLOPE_BAND_KMH", {"x": (265.0, 290.0)})
    rows = {r["k"]: r for r in fi.v1_nodes(d, geo(), "x")}
    assert set(rows) == {2, 3}                # node 5 (pre-brake LIFT) is excused
    assert rows[2]["cls"] == "lift" and rows[3]["cls"] == "part"
    tolp = fo.Tol().p_kw(PICE, cap_fn(d["v"][3]))
    assert rows[3]["gap"] == pytest.approx(50.0 / tolp)
    assert rows[3]["on_slope"] and rows[2]["on_slope"]        # 273.6 / 266.4 km/h
    assert rows[3]["slope"] == pytest.approx(0.0)             # 76 m/s: flat stretch
    assert fi.v1_nodes(d, geo(), "unlisted")[0]["on_slope"] is False
    monkeypatch.setattr(fi, "SLOPE_BAND_KMH", {"x": (260.0, 270.0)})
    rows = {r["k"]: r for r in fi.v1_nodes(d, geo(), "x")}
    assert rows[2]["on_slope"] and not rows[3]["on_slope"]   # 266.4 in, 273.6 out


def test_v1_nodes_slope_is_dcap_dv():
    d = lap()
    for key in ("v", "p_k", "f_x"):
        d[key] = d[key].copy()
    d["v"][3] = 85.0                           # 306 km/h: inside cap_fn's 80-90 m/s slope
    d["p_k"][3] = cap_fn(85.0) - 50.0          # 50 kW under a 150 kW ceiling: PART
    d["f_x"][3] = fo.drive_force_avail(85.0, PICE, d["p_k"][3], ETA, C)
    rows = {r["k"]: r for r in fi.v1_nodes(d, geo(), "x")}
    assert rows[3]["cls"] == "part"
    assert rows[3]["slope"] == pytest.approx(-30.0)           # 300 kW over 10 m/s


def test_p57_lines():
    part = dict(cls="part", on_slope=True)
    assert fi.p57_lines({})[0].startswith("P57-1, P57-2: n/a")
    L = fi.p57_lines({"r26": [part, part], "r27_a5": [part]})
    assert L[0].startswith("P57-1: PASS") and L[1].startswith("P57-2: PASS")
    L = fi.p57_lines({"r26": [part, dict(cls="super", on_slope=True)]})
    assert "MISSED" in L[0] and L[1].startswith("P57-2: PASS")
    L = fi.p57_lines({"r26": [part, dict(cls="part", on_slope=False)]})
    assert L[0].startswith("P57-1: PASS") and "MISSED" in L[1]


# ---- decision 58 (a): the size of a V1 FAIL --------------------------------------
def test_bad_share_is_the_time_share_of_the_bad_nodes():
    a = fi.lap_args(lap(), geo())
    kw = {k: v for k, v in a.items() if k != "s"}
    codes = fo.classify(**kw)
    _, bad = fo.ramp_ok(codes, fi.N_RAMP)
    assert list(bad) == [2]
    n, _, w = fo.periodic_weights(a["s"], a["v"])
    om = np.isin(codes[:n], fo.OMEGA_P)
    assert fi.bad_share(codes, a["s"], a["v"], bad) == pytest.approx(w[2] / w[om].sum())
    assert fi.bad_share(codes, a["s"], a["v"], []) == 0.0


def test_judge_prints_the_v1_share(monkeypatch):
    d = lap()
    d.update(E=np.full(N + 1, 30.0), shadow=0.0)
    monkeypatch.setattr(fi, "index_sets", lambda: ("x",))
    monkeypatch.setattr(fi, "free_sets", lambda: ("x",))
    monkeypatch.setattr(fi, "ref_dir", lambda st: None)
    monkeypatch.setattr(fi, "ranked_laps", lambda folder, cap, **kw: ([("base", d)], ["base"], False))
    monkeypatch.setattr(fi, "free_ranked", lambda st: ([("base", d)], ["base"], False))
    monkeypatch.setattr(fi, "pending_free", lambda st: [])
    monkeypatch.setattr(fi, "warm_set", lambda st: False)
    res = fi.analyse_context({"x": dict(geo(), t3p=99.0)})
    assert res["free"]["x"]["v1_share"] > 0.0
    line = next(x for x in fi.judge(res) if x.startswith("V1 not-excused"))
    assert f"{100 * res['free']['x']['v1_share']:.2f} %" in line and "RES_F_eff" in line