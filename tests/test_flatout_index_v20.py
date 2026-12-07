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
    monkeypatch.setattr(fi, "ranked_laps", lambda folder, cap: ([("base", d)], ["base"], False))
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