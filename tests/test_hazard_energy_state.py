"""Energy-state slow-car verification (hazard/energy_state.py), synthetic only.

World: a 1200 m window, hairpin apex at node 0, straight, hairpin apex at the end.
Constants illustrative (Suzuka-like). Pre-registered:
  1. harvest uses the C5.2.21 inverse (P/0.97), deploy the forward factor;
  2. a long flat straight approaches the power-limited terminal speed of the cubic
     eta P = q_d v^3 + c_rr m g v  (no downforce rolling term at q_l = 0 case);
  3. ordering v_S- <= v_S0 <= v_pinned(+deploy) everywhere;
  4. the S- harvest never exceeds the budget, and binds when the budget is small;
  5. braking steps carry P_dc = 0 and the ledger is counted on the final profile;
  6. pinned P_dc = 0 reproduces S0 exactly (the validation leg is the same pass);
  7. entry speed is respected and the exit respects the grip-limited apex speed.
"""
import numpy as np
import pytest

from stresstest.hazard.energy_state import closing_speed, k_mech_w, window_pass
from stresstest.physics.grip import G_STD, apex_speed

M, MU, QL, QD, CRR, ETA, EFF = 770.0, 1.657, 3.323, 0.73, 0.012, 0.95, 0.97
H = 6.0
N = 201                                      # 1200 m
S = np.arange(N) * H
KAPPA = (0.05 * np.exp(-0.5 * (S / 15.0) ** 2)
         + 0.05 * np.exp(-0.5 * ((S - S[-1]) / 15.0) ** 2))
THETA = np.zeros(N)
V_GRID = np.linspace(5.0, 110.0, 400)
PICE = np.full_like(V_GRID, 375e3)
TQ_HAR = np.minimum(1.2e3 * V_GRID, 350.0)   # rises to the 350 kW cap by ~29 m/s
KW = dict(m=M, mu=MU, q_l=QL, q_d=QD, c_rr=CRR, g=G_STD, eta_dt=ETA, eff_corr=EFF,
          v_grid=V_GRID, pice_grid=PICE, tq_har_grid=TQ_HAR)
V0 = 18.0                                   # below the hairpin apex speed (~19.5)


def _run(mode, **over):
    kw = dict(KW)
    kw.update(over)
    return window_pass(V0, KAPPA, THETA, H, mode=mode, **kw)


def test_c5_2_21_inverse_for_harvest():
    assert float(k_mech_w(100.0, EFF)) == pytest.approx(97e3)
    assert float(k_mech_w(-100.0, EFF)) == pytest.approx(-100e3 / 0.97)
    assert float(k_mech_w(-100.0, EFF, harvest_inverse=False)) == pytest.approx(-97e3)


def test_terminal_speed_power_limited():
    # long flat straight, no corners, q_l = 0 so the rolling term is constant
    n = 3001
    k = np.zeros(n)
    r = window_pass(60.0, k, np.zeros(n), H, mode="S0", **{**KW, "q_l": 0.0})
    vt = np.roots([QD, 0.0, CRR * M * G_STD, -ETA * 375e3])
    vt = float(np.real(vt[np.isreal(vt)]).max())
    assert r.v[-1] == pytest.approx(vt, rel=5e-3)


def test_power_ordering():
    s0, sm = _run("S0"), _run("S-")
    dep = _run("pinned", p_dc_pinned=np.full(N, 350.0))
    assert np.all(sm.v <= s0.v + 1e-12)
    assert np.all(s0.v <= dep.v + 1e-12)
    assert sm.v.max() < s0.v.max() - 1.0          # harvest actually slows it


def test_budget_respected_and_binds():
    free = _run("S-")
    small = _run("S-", budget_mj=0.5)
    assert not free.budget_binds and free.harvest_mj > 0.5
    assert small.budget_binds
    assert small.harvest_mj <= 0.5 + 1e-9
    assert np.all(small.v >= free.v - 1e-12)        # less harvest -> not slower


def test_braking_steps_carry_no_power_and_ledger_matches():
    r = _run("S-")
    v = r.v
    brake = v < r.v_fwd - 1e-12                   # the backward pass lowered it
    assert brake.any() and (~brake).any()
    assert np.all(r.p_dc[brake] == 0.0)
    assert np.all(r.p_dc[:-1][~brake[:-1]] < 0.0)  # harvesting everywhere else
    led = np.sum(np.maximum(-r.p_dc[:-1], 0.0) * H / v[:-1]) / 1e3
    assert r.harvest_mj == pytest.approx(led, rel=1e-12)


def test_pinned_zero_is_s0():
    a = _run("S0")
    b = _run("pinned", p_dc_pinned=np.zeros(N), harvest_inverse=False)
    np.testing.assert_array_equal(a.v, b.v)


def test_entry_and_exit():
    r = _run("S0")
    assert r.v[0] == pytest.approx(V0)
    v_apex = apex_speed(M, KAPPA[-1], 0.0, MU, QL, G_STD)
    assert r.v[-1] <= v_apex + 1e-9


def test_closing_speed():
    d, k = closing_speed([10.0, 30.0, 20.0], [10.0, 5.0, 19.0])
    assert d == 25.0 and k == 1


def test_unknown_mode():
    with pytest.raises(ValueError):
        _run("sideways")


def test_entry_above_apex_is_capped():
    r = window_pass(25.0, KAPPA, THETA, H, mode="S0", **KW)
    assert r.v[0] == pytest.approx(apex_speed(M, KAPPA[0], 0.0, MU, QL, G_STD))


def test_corner_exit_is_grip_limited():
    # leaving the hairpin at 12 m/s the friction-circle remainder (~12 kN) is far
    # below the powertrain force (~30 kN) at both Heun stages, and the step stays
    # under the next node's lateral ceiling (~20 m/s), so the step must be the
    # trapezoid of the two grip-limited accelerations exactly
    from stresstest.physics.eom import resistive_force
    from stresstest.physics.grip import max_long_force

    def a(v, i):
        fg = max_long_force(M, v, KAPPA[i], 0.0, MU, QL, G_STD)
        assert fg < 0.5 * ETA * 375e3 / v                   # grip, not power
        return 2 * (fg - resistive_force(M, v, 0.0, QD, QL, CRR, G_STD)) / M

    v0 = 12.0
    r = window_pass(v0, KAPPA, THETA, H, mode="S0", **KW)
    a0 = a(v0, 0)
    vs = np.sqrt(v0 ** 2 + H * a0)
    v1_sq = v0 ** 2 + 0.5 * H * (a0 + a(vs, 1))
    assert v1_sq < apex_speed(M, KAPPA[1], 0.0, MU, QL, G_STD) ** 2
    assert r.v_fwd[1] ** 2 == pytest.approx(v1_sq, rel=1e-12)


def test_second_order_in_h():
    # smooth power-limited acceleration (no corner, q_l = 0 so grip never binds):
    # halving h must cut the end-speed error ~4x (second order), not ~2x
    length, v0 = 600.0, 30.0

    def end_speed(h):
        n = int(round(length / h)) + 1
        r = window_pass(v0, np.zeros(n), np.zeros(n), h, mode="S0",
                        **{**KW, "q_l": 0.0})
        return r.v[-1]

    ref = end_speed(0.25)
    e = [abs(end_speed(h) - ref) for h in (8.0, 4.0, 2.0)]
    assert e[0] > 0
    for big, small in zip(e, e[1:]):
        assert 3.0 < big / small < 5.0


def test_exit_cap_respected():
    # an exit cap below the grip-limited apex speed is met exactly, and the car
    # brakes earlier for it (never faster than the uncapped pass)
    free = _run("S0")
    vx = 0.8 * free.v[-1]
    cap = _run("S0", v_exit=vx)
    assert cap.v[-1] == pytest.approx(vx)
    assert np.all(cap.v <= free.v + 1e-12)
    assert np.sum(cap.v < cap.v_fwd - 1e-12) > np.sum(free.v < free.v_fwd - 1e-12)

def test_s_plus_net_crank_power_non_negative():
    # a weak ICE (200 kW < 350/0.97) makes the S-+ crank limit bind: harvest is
    # 0.97 x 200 = 194 kW DC, net crank power 0, never negative
    weak = np.full_like(V_GRID, 200e3)
    r = _run("S-+", pice_grid=weak)
    trac = r.v >= r.v_fwd - 1e-12
    assert np.all(r.p_dc[:-1][trac[:-1]] >= -EFF * 200.0 - 1e-9)
    assert r.p_dc[:-1][trac[:-1]].min() == pytest.approx(-EFF * 200.0)
    net = 200e3 + k_mech_w(r.p_dc, EFF)
    assert np.all(net[:-1][trac[:-1]] >= -1e-6)


def test_s_plus_ordering():
    for pice in (PICE, np.full_like(V_GRID, 200e3)):
        sm = _run("S-", pice_grid=pice)
        sp = _run("S-+", pice_grid=pice)
        s0 = _run("S0", pice_grid=pice)
        assert np.all(sm.v <= sp.v + 1e-9) and np.all(sp.v <= s0.v + 1e-9)


def test_s_plus_equals_s_minus_when_ice_strong():
    # 375 kW ICE > 361 kW crank harvest: the S-+ limit never binds
    np.testing.assert_allclose(_run("S-+").v, _run("S-").v, rtol=0, atol=1e-12)


def test_s_plus_budget_respected():
    r = _run("S-+", budget_mj=0.5)
    assert r.budget_binds and r.harvest_mj <= 0.5 + 1e-9


# ---- start-delay scan (worst placement of a binding harvest budget) -------------
def _fast():
    return _run("pinned", p_dc_pinned=np.full(N, 350.0)).v


def _scan(mode, budget):
    from stresstest.hazard.energy_state import scan_harvest_start
    return scan_harvest_start(_fast(), V0, KAPPA, THETA, H, mode=mode,
                              budget_mj=budget, **KW)


def test_harvest_start_respected():
    r = _run("S-", harvest_start=100)
    trac = r.v >= r.v_fwd - 1e-12
    assert np.all(r.p_dc[:100] == 0.0)
    assert np.all(r.p_dc[100:-1][trac[100:-1]] < 0.0)


@pytest.mark.parametrize("mode", ["S-", "S-+"])
def test_scan_beats_greedy_when_budget_binds(mode):
    # synthetic, 375 kW ICE, B = 0.6 MJ: greedy 18.4 km/h -> scan 27.1 (S-)
    greedy = _run(mode, budget_mj=0.6)
    hg, _ = closing_speed(_fast(), greedy.v)
    r, a, hs, k, nrej = _scan(mode, 0.6)
    assert greedy.budget_binds
    assert hs > hg + 1.0 and a > 0
    assert hs == pytest.approx(closing_speed(_fast(), r.v)[0])
    assert r.harvest_mj <= 0.6 + 1e-9


def test_scan_is_greedy_when_budget_slack():
    greedy = _run("S-")
    hg, _ = closing_speed(_fast(), greedy.v)
    r, a, hs, _, nrej = _scan("S-", np.inf)
    assert nrej == 0
    assert a == 0 and hs == hg
    np.testing.assert_array_equal(r.v, greedy.v)


def test_scan_rejects_other_modes():
    with pytest.raises(ValueError):
        _scan("S0", 1.0)



def test_scan_rejects_profiles_below_valid_speed():
    # weak ICE at low speed: S- brakes the car to the integration floor from a slow
    # exit; with v_valid = 5 m/s no returned profile may go below it
    from stresstest.hazard.energy_state import scan_harvest_start
    pice = np.interp(V_GRID, [5, 30, 110], [120e3, 375e3, 375e3])
    kw = {**KW, "pice_grid": pice}
    fast = window_pass(V0, KAPPA, THETA, H, mode="pinned",
                       p_dc_pinned=np.full(N, 350.0), **kw).v
    greedy = window_pass(V0, KAPPA, THETA, H, mode="S-", budget_mj=0.3, **kw)
    assert greedy.v.min() < 5.0                       # the pathology exists
    r, a, hs, k, nrej = scan_harvest_start(fast, V0, KAPPA, THETA, H, mode="S-",
                                           budget_mj=0.3, v_valid=5.0, **kw)
    assert nrej > 0
    assert r is None or r.v.min() >= 5.0
    if r is not None:
        assert a > 0 and hs == pytest.approx(closing_speed(fast, r.v)[0])



def test_scan_runs_when_greedy_invalid_even_if_unbudgeted():
    from stresstest.hazard.energy_state import scan_harvest_start
    pice = np.interp(V_GRID, [5, 30, 110], [120e3, 375e3, 375e3])
    kw = {**KW, "pice_grid": pice}
    fast = window_pass(V0, KAPPA, THETA, H, mode="pinned",
                       p_dc_pinned=np.full(N, 350.0), **kw).v
    g = window_pass(V0, KAPPA, THETA, H, mode="S-", **kw)
    assert not g.budget_binds and g.v.min() < 5.0
    r, a, hs, k, nrej = scan_harvest_start(fast, V0, KAPPA, THETA, H, mode="S-",
                                           budget_mj=np.inf, v_valid=5.0, **kw)
    assert r is not None and r.v.min() >= 5.0 and a > 0 and nrej > 0



def test_sliding_mode_chatter_within_bound():
    # an ICE step at a shift speed where the S- net drive changes sign: S- and S-+
    # both slide on the shift speed and the discrete passes swap order inside the
    # chatter band -- never by more than sliding_chatter_bound
    from stresstest.hazard.energy_state import (sliding_chatter_bound,
                                                table_power_jump_w)
    vs = 27.6
    vg = np.sort(np.r_[np.linspace(5, 110, 400), vs - 1e-6, vs + 1e-6])
    pice = np.where(vg < vs, 380e3, 340e3)
    tq = np.full_like(vg, 350.0)
    kw = {**KW, "v_grid": vg, "pice_grid": pice, "tq_har_grid": tq, "q_l": 0.0}
    n = 600
    k, th = np.zeros(n), np.zeros(n)
    sm = window_pass(35.0, k, th, 6.0, mode="S-", **kw)
    sp = window_pass(35.0, k, th, 6.0, mode="S-+", **kw)
    d = sm.v - sp.v
    assert d.max() > 1e-3                      # the order really does swap
    dp = table_power_jump_w(vg, pice, tq, EFF)
    assert dp == pytest.approx(40e3)
    bound = sliding_chatter_bound(np.minimum(sm.v, sp.v), 6.0, M, ETA, dp)
    assert np.all(d <= bound)
    assert abs(sm.v[n // 2:].mean() - vs) < 0.5   # both slide on the shift speed