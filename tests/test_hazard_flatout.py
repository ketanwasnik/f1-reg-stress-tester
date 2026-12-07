"""Flat-out index kernel (D-B, decision 31) on a synthetic lap with known classes.

Synthetic periodic lap, 12 nodes + the duplicate, uniform h = 10 m. m = 770 kg,
mu = 1.657, q_l = 3.323, theta = 0. Ceilings: P_ice,max = 400 kW, P_ceil = 300 kW.
Each node is built to sit in one class, by construction (expected codes below):

  node  v [m/s]  kappa    F_x                      P_k [kW]   class
  0-3   80       0        F_avail(300)             300        FLAT
  4     80       0        F_avail(150)             150        PART
  5     80       0        F_avail(-200)            -200       SUPER
  6     80       0        0.5 F_avail(300)         300        LIFT
  7     40       grip-sat F_x at u = 1             300        GRIP
  8-9   60       0        -20 kN                   -300       BRAKE
  10    85       0        F_avail(0)               0          FLAT (tapered cap 0)
  11    80       0        F_avail(300)             300        FLAT

Node 10 sits under a ceiling of 0 kW (a taper): decision 31 counts it FLAT.
Decisions 51-53 (v20 classifier fixes): u_mid (downstream midpoint grip), LIFT
ramps, and the ramp floor, each on the same lap.
"""
import numpy as np
import pytest

from stresstest.hazard import flatout as fo

M, MU, QL, G = 770.0, 1.657, 3.323, 9.81
ETA, C = 0.95, 0.97
PICE = 400e3
H = 10.0


def favail(v, pk):
    return fo.drive_force_avail(v, PICE, pk, ETA, C)


def lap():
    v = np.array([80, 80, 80, 80, 80, 80, 80, 40, 60, 60, 85, 80], float)
    pk = np.array([300, 300, 300, 300, 150, -200, 300, 300, -300, -300, 0, 300], float)
    kappa = np.zeros(12)
    fx = favail(v, pk)
    fx[6] *= 0.5
    fx[8:10] = -20e3
    # node 7: a corner at the grip limit with F_x = 2 kN of drive
    n7 = M * G + QL * 40.0 ** 2
    fy = np.sqrt((MU * n7) ** 2 - 2e3 ** 2)
    kappa[7] = fy / (M * 40.0 ** 2)
    fx[7] = 2e3
    ceil = np.full(12, 300.0)
    ceil[10] = 0.0
    s = np.arange(13) * H
    close = lambda a: np.append(a, a[0])
    return dict(s=s, v=close(v), f_x=close(fx), p_k_kw=close(pk), kappa=close(kappa),
                theta=np.zeros(13), m=M, mu=MU, q_l=QL,
                p_ice_max_w=np.full(13, PICE), p_ceil_kw=close(ceil),
                eta_dt=ETA, eff_corr=C)


EXPECT = [fo.FLAT] * 4 + [fo.PART, fo.SUPER, fo.LIFT, fo.GRIP, fo.BRAKE, fo.BRAKE,
                          fo.FLAT, fo.FLAT]


def codes(**over):
    a = lap()
    a.update(over)
    s = a.pop("s")
    return fo.classify(**a)[:12], s


def test_known_classes():
    c, _ = codes()
    assert list(c) == EXPECT


def test_twins_match_casadi_kernel():
    ca = pytest.importorskip("casadi")
    from stresstest.physics import collocation as co
    for v, pk in ((80.0, 300.0), (60.0, -250.0), (85.0, 0.0), (30.0, 1e-3)):
        ref = float(co._drive_force(ca.DM(v), PICE, ca.DM(pk), ETA, C))
        assert fo.drive_force_avail(v, PICE, pk, ETA, C) == pytest.approx(ref, rel=1e-12)
    a = lap()
    for k in range(12):
        margin = float(co._grip_sq_margin(M, a["v"][k], a["kappa"][k], 0.0, MU, QL, G,
                                          a["f_x"][k]))
        u = fo.friction_use(a["v"][k], a["f_x"][k], a["kappa"][k], 0.0, M, MU, QL, G)
        assert 1.0 - u ** 2 == pytest.approx(margin, abs=1e-12)


def test_shares_and_partition():
    a = lap()
    c, s = codes()
    sh = fo.shares(np.append(c, c[0]), s, a["v"])
    assert fo.partition_ok(sh)
    # Omega_P = nodes 0-6, 10, 11 (9 nodes); FLAT 6, PART/SUPER/LIFT 1 each
    assert sh["omega_m"] == pytest.approx(9 * H)
    assert sh["dist"]["flat"] == pytest.approx(6 / 9)
    for k in ("part", "super", "lift"):
        assert sh["dist"][k] == pytest.approx(1 / 9)
    # time weighting: node 10 is faster (85 vs 80) -> FLAT time share below 6/9
    wt = np.array([1 / 80] * 7 + [1 / 85, 1 / 80])
    assert sh["time"]["flat"] == pytest.approx((wt[:4].sum() + wt[7:].sum()) / wt.sum())
    assert sh["lap_dist"]["brake"] == pytest.approx(2 / 12)


# ---- mutations: each class boundary moves the node, and only that node ----------
@pytest.mark.parametrize("node,mut,expect", [
    (0, ("f_x", 0.99), fo.LIFT),          # 1 % short of the force ceiling -> LIFT
    (0, ("f_x", 0.997), fo.FLAT),         # inside tol_f = 0.5 %
    (4, ("p_k_kw", 300 / 150), fo.FLAT),  # deploy to the cap -> FLAT
    (5, ("p_k_kw", -0.001 / -200), fo.PART),   # |P_k| inside tol_p -> not SUPER
    (4, ("p_k_kw", 297.0 / 150), fo.FLAT),     # 3 kW short: inside tol_p(80) ~3.5 kW
    (4, ("p_k_kw", 295.0 / 150), fo.PART),     # 5 kW short: outside
    (7, ("f_x", 0.0), fo.GRIP),           # still at u ~ 1
    (8, ("f_x", 1e-9), fo.BRAKE),         # a hair of brake force is still BRAKE
    (8, ("f_x", -1e-6), fo.LIFT),         # +0.02 N on a straight: coasting = LIFT
])
def test_mutations(node, mut, expect):
    a = lap()
    key, k = mut
    a[key] = a[key].copy()
    a[key][node] *= k
    if key == "p_k_kw":               # keep the force on its (new) ceiling
        a["f_x"] = a["f_x"].copy()
        a["f_x"][node] = favail(a["v"][node], a["p_k_kw"][node])
    s = a.pop("s")
    c = fo.classify(**a)[:12]
    assert c[node] == expect
    others = [i for i in range(12) if i != node]
    assert [c[i] for i in others] == [EXPECT[i] for i in others]


def test_brake_beats_grip_and_grip_beats_power():
    a = lap()
    a["f_x"] = a["f_x"].copy()
    a["f_x"][7] = -1.0                 # braking at the grip limit -> BRAKE, not GRIP
    s = a.pop("s")
    assert fo.classify(**a)[7] == fo.BRAKE


def test_sensitivity_on_clean_lap_is_zero():
    worst, per = fo.sensitivity(lap())
    assert worst == 0.0
    assert set(per) == {0.5, 2.0}


def test_sensitivity_flags_a_boundary_node():
    a = lap()
    a["f_x"] = a["f_x"].copy()
    a["f_x"][0] *= 0.992               # 0.8 % short: LIFT at tol 0.5 %, FLAT at x2
    worst, _ = fo.sensitivity(a)
    assert worst > fo.RES_F


def test_weights_need_uniform_mesh():
    s = np.array([0.0, 10.0, 21.0, 30.0])
    with pytest.raises(ValueError):
        fo.periodic_weights(s, np.ones(4))


def test_no_power_limited_distance_raises():
    c = np.full(13, fo.BRAKE)
    with pytest.raises(ValueError):
        fo.shares(c, np.arange(13) * H, np.full(13, 50.0))


def test_dt_em_relaxed_and_resolution():
    assert fo.dt_em(92.528, 91.9) == pytest.approx(0.628)
    assert fo.relaxed_ok(np.array([30.0, 12.0, 11.0]), 0.0)
    assert not fo.relaxed_ok(np.array([30.0, 0.2]), 0.0)       # store nearly empty
    assert not fo.relaxed_ok(np.array([30.0, 12.0]), 0.05)     # cap still binds
    assert fo.RES_T_S == pytest.approx(0.0352, abs=1e-4)


def test_attribution():
    out = fo.attribution(0.5, 0.8, {"a": 0.6, "b": 0.55})
    assert out["delta"] == pytest.approx(0.3)
    assert out["rungs"] == {"a": pytest.approx(0.1), "b": pytest.approx(0.05)}
    assert out["interaction"] == pytest.approx(0.15)


def test_tol_p_scale():
    # 0.5 % of (400 kW ICE + 300 kW MGU-K) = 3.5 kW; a zero (tapered) cap -> 2 kW
    assert fo.Tol().p_kw(400e3, 300.0) == pytest.approx(3.5)
    assert fo.Tol().p_kw(400e3, 0.0) == pytest.approx(2.0)


def test_ramp_ok():
    B, G_, P, F, L, S = fo.BRAKE, fo.GRIP, fo.PART, fo.FLAT, fo.LIFT, fo.SUPER
    ok, bad = fo.ramp_ok(np.array([F, F, P, B, B, G_, P, F, F, F, F, F, F, F]))
    assert ok and bad.size == 0
    ok, bad = fo.ramp_ok(np.array([F, F, F, F, F, P, F, F, B, B, F, F, F, F]))
    assert not ok and list(bad) == [5]                 # mid-straight PART: not a ramp
    # decision 52: LIFT next to an edge is a ramp, exactly as PART
    ok, bad = fo.ramp_ok(np.array([F, F, F, F, F, L, B, B, F, F, F, F, F, F]))
    assert ok and bad.size == 0
    ok, bad = fo.ramp_ok(np.array([F, F, L, F, F, F, F, F, B, B, F, F, F, F]))
    assert not ok and list(bad) == [2]                 # mid-straight LIFT still fails
    ok, bad = fo.ramp_ok(np.array([F, F, F, F, F, S, B, B, F, F, F, F, F, F]))
    assert not ok and list(bad) == [5]                 # SUPER is never excused
    # periodic: a LIFT at the last node is 1 node from a BRAKE at node 0
    ok, _ = fo.ramp_ok(np.array([B, F, F, F, F, F, F, F, F, F, F, F, F, L]))
    assert ok


def test_ramp_ok_edge_width():
    B, F, L = fo.BRAKE, fo.FLAT, fo.LIFT
    c = np.array([F, F, F, F, L, F, F, B, F, F, F, F, F, F])   # LIFT 3 nodes upstream
    assert not fo.ramp_ok(c, 2)[0]
    assert fo.ramp_ok(c, 3)[0]


def test_ramp_floor_is_the_excused_time_share():
    a = lap()
    c, s = codes()
    # EXPECT: PART 4, SUPER 5, LIFT 6 next to GRIP 7. Excused: PART 4 (3 from GRIP 7:
    # no), LIFT 6 (1 from GRIP 7: yes). Omega_P time = 7 nodes at 80, 1 at 85, 1 at 80.
    full = np.append(c, c[0])
    wt = np.array([1 / 80] * 7 + [1 / 85, 1 / 80])
    assert fo.ramp_floor(full, s, a["v"], 2) == pytest.approx((1 / 80) / wt.sum())
    # wider ramp: PART 4 (3 from node 7) now excused too
    assert fo.ramp_floor(full, s, a["v"], 3) == pytest.approx((2 / 80) / wt.sum())


# ---- decision 51: grip at the downstream Hermite-Simpson midpoint --------------
# m_eff != m on purpose (gamma = 0.03): the twins must carry m_eff, not m
VEH = dict(m=M, m_eff=M * 1.03, q_d=0.48, q_l=QL, c_rr=0.012, g=G)


def test_node_dvds_matches_kernel():
    ca = pytest.importorskip("casadi")
    from stresstest.physics import collocation as co
    for v, fx, th in ((80.0, 9e3, 0.0), (45.0, -3e4, 0.02), (90.0, 1e3, -0.01)):
        ref = float(co._node_rhs(ca.DM(v), 0.0, ca.DM(fx), VEH["m"], VEH["m_eff"],
                                 VEH["q_d"], VEH["q_l"], VEH["c_rr"], G, th)[0])
        assert fo.node_dvds(v, fx, th, **VEH) == pytest.approx(ref, rel=1e-12)


def test_midpoint_speed_is_the_kernel_cubic():
    """v_m = chord + (h/8)(v'_k - v'_k+1), the collocation.py midpoint rebuild."""
    v = np.array([60.0, 66.0, 70.0, 55.0])
    fx = np.array([12e3, 9e3, -30e3, -25e3])
    th = np.array([0.0, 0.01, 0.0, -0.01])
    dv = fo.node_dvds(v, fx, th, **VEH)
    want = 0.5 * (v[:-1] + v[1:]) + (H / 8.0) * (dv[:-1] - dv[1:])
    got = fo.midpoint_speed(v, fx, th, H, **VEH)
    assert got == pytest.approx(want, rel=1e-14)
    # before a brake point the cubic midpoint sits ABOVE the chord (v'_k+1 << 0)
    assert got[1] > 0.5 * (v[1] + v[2])
    # more drive at node k raises midpoint k and lowers midpoint k-1
    fx2 = fx.copy()
    fx2[1] += 1e3
    got2 = fo.midpoint_speed(v, fx2, th, H, **VEH)
    assert got2[1] > got[1] and got2[0] < got[0]


def test_midpoint_use_twin_of_kernel_margin():
    pytest.importorskip("casadi")
    from stresstest.physics import collocation as co
    v = np.array([50.0, 52.0, 55.0])
    fx = np.array([8e3, 7e3, 6e3])
    fxm = np.array([7.5e3, 6.5e3])
    kap = np.array([0.004, 0.003, 0.001])
    th = np.zeros(3)
    um = fo.midpoint_use(v, fx, fxm, kap, th, H, mu=MU, **VEH)
    vm = fo.midpoint_speed(v, fx, th, H, **VEH)
    for k in range(2):
        margin = float(co._grip_sq_margin(M, vm[k], 0.5 * (kap[k] + kap[k + 1]), 0.0,
                                          MU, QL, G, fxm[k]))
        assert 1.0 - um[k] ** 2 == pytest.approx(margin, abs=1e-12)


def _umid(**sat):
    u = np.full(12, 0.5)
    for k, val in sat.items():
        u[int(k[1:])] = val
    return u


def test_downstream_midpoint_makes_grip():
    c, _ = codes(u_mid=_umid(m0=1.0))
    assert c[0] == fo.GRIP
    assert [c[i] for i in range(1, 12)] == EXPECT[1:]


def test_upstream_midpoint_does_not():
    # node 0's upstream midpoint is midpoint 11 (periodic): drive at 0 lowers it
    c, _ = codes(u_mid=_umid(m11=1.0))
    assert c[0] == fo.FLAT
    assert c[11] == fo.GRIP                          # it IS node 11's downstream one


def test_duplicate_node_takes_midpoint_zero():
    a = lap()
    a["u_mid"] = _umid(m0=1.0)
    a.pop("s")
    full = fo.classify(**a)
    assert full[12] == full[0] == fo.GRIP


def test_midpoint_grip_never_overrides_brake():
    c, _ = codes(u_mid=_umid(m8=1.0))
    assert c[8] == fo.BRAKE


def test_midpoint_threshold_and_length():
    c, _ = codes(u_mid=_umid(m0=0.996))              # inside tol_g = 0.5 %
    assert c[0] == fo.GRIP
    c, _ = codes(u_mid=_umid(m0=0.994))
    assert c[0] == fo.FLAT
    with pytest.raises(ValueError):
        codes(u_mid=np.full(13, 0.5))


def test_none_is_the_node_only_classifier():
    c0, _ = codes()
    c1, _ = codes(u_mid=None)
    assert list(c0) == list(c1) == EXPECT


def test_sensitivity_scales_the_midpoint_test():
    a = lap()
    a["u_mid"] = _umid(m0=0.993)          # FLAT at tol 0.5 %, GRIP at x2 (1 %)
    worst, _ = fo.sensitivity(a)
    assert worst > 0.0