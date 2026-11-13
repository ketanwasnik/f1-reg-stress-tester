"""Direct-collocation kernel tests (physics/collocation.py).

Synthetic world only (no OpenF1, no I/O, no plotting): an 800 m closed loop with
one tight hairpin, illustrative gears, ~100 nodes, so each IPOPT solve takes a few
seconds. Solves are cached per module. Expected values are pre-registered here
(Rule 25) and run locally with pytest (Rule 28).

What is locked:
  1. Mirrors   -- the CasADi force / grip / EOM expressions equal the repo kernels
                  (eom, grip, powertrain) they claim to mirror.
  2. Ledger    -- deploy = drawdown + harvest; E(0) full, E inside the window,
                  E(L) at the floor; every P_k inside the C5.2.7 / C5.2.8 caps.
  3. Binding   -- a binding recharge cap is used to the cap with a positive shadow
                  price; a slack one has ~zero shadow and a faster lap (monotone).
  4. C4        -- the C5.2.11 torque-cap tables are enforced when they bind.
  5. Rule plumbing (step-5 C) -- the C5.2.7 / C5.2.9 values are required inputs
                  (missing -> TypeError) and an R27 cap actually reaches the solver.
  6. Validation leg -- a pinned deploy solves, stays pinned, shadow is NaN.
  7. Regression -- the binding lap is pinned to its value at commit time.
  8. Envelope (D-A, Option B) -- the hazard-envelope mode holds the J_reg budget,
                  brackets the reference peak on both sides, is monotone in delta_T,
                  its budget dual matches the finite-difference slope (envelope
                  theorem), stays legal, and refuses an incomparable eps.

World constants are illustrative (tests, not results); SoC window and recharge
caps are scaled to this short lap so that the cap can bind at all (the real
8.5 / 4 MJ caps cannot be reached in ~20 s).
"""
import numpy as np
import pytest

ca = pytest.importorskip("casadi")

from stresstest.physics import collocation as co  # noqa: E402
from stresstest.physics.eom import (C_RR_DEFAULT, dv_ds, effective_mass,  # noqa: E402
                                    resistive_force)
from stresstest.physics.gearsel import build_schedule, engine_speed_geared  # noqa: E402
from stresstest.physics.grip import G_STD, max_long_force  # noqa: E402
from stresstest.physics.powertrain import drive_force  # noqa: E402

M, MU, Q_L, Q_D = 798.0, 1.657, 3.323, 0.73
ERS_R26, ERS_R27 = 350.0, 375.0       # C5.2.7 values (R26 / R27), as the rulebook holds
SOC = 1.0                             # MJ; window scaled to the short lap
R_BIND, R_SLACK = 0.5, 1.0            # MJ; binding / slack recharge caps on this lap
LAP_BIND_REF = 19.9616                # s; binding lap at commit time (regression)
TOL_LAP = 1e-3                        # s; cross-platform IPOPT/MUMPS tolerance
TOL_KW = 1e-3                         # kW; constraint satisfaction tolerance

# ---- synthetic world -------------------------------------------------------
L = 800.0
S = np.linspace(0.0, L, 101)
KAPPA = 0.22 * np.exp(-0.5 * ((S - 300.0) / 25.0) ** 2) + 1e-4   # hairpin ~R4.5 m
KAPPA[-1] = KAPPA[0]
THETA = np.zeros_like(S)
SCHED = build_schedule({i + 1: k for i, k in enumerate(
    (360.0, 300.0, 255.0, 220.0, 192.0, 172.0, 158.0, 146.0))}, 11199.0)
V_GRID = np.linspace(5.0, 100.0, 400)
_, _N = engine_speed_geared(SCHED, V_GRID)
_OMEGA = 2.0 * np.pi * _N / 60.0
PICE = np.maximum(np.minimum(375e3 * _N / 10500.0, 375e3), 50e3)

V_WARM = np.full_like(S, 30.0)
V_WARM[S < 300] = np.linspace(60.0, 12.0, int((S < 300).sum()))
V_WARM[S >= 300] = np.linspace(12.0, 70.0, int((S >= 300).sum()))
V_WARM[-1] = V_WARM[0]
PK_WARM = np.where((S >= 300) & (S < 450), 350.0, 100.0)
PK_WARM[-1] = PK_WARM[0]


def _deploy_cap(cap):
    """C5.2.8 i (R26 inactive) clipped by the C5.2.7 cap, as build_cap_tables does."""
    return np.clip(np.minimum(1800.0 - 5.0 * 3.6 * V_GRID, cap), 0.0, None)


def _tables(cap, torque_kw=None):
    """Cap tables; torque caps from C5.2.11 (500 Nm, C5.2.21 asymmetric), clipped at
    the C5.2.7 cap. torque_kw overrides both with a flat value (C4-binding test)."""
    if torque_kw is None:
        tq_d = np.minimum(500.0 * _OMEGA / 0.97 / 1e3, cap)
        tq_h = np.minimum(500.0 * _OMEGA * 0.97 / 1e3, cap)
    else:
        tq_d = tq_h = np.full_like(V_GRID, float(torque_kw))
    return dict(v_grid=V_GRID, pice_max_grid=PICE, deploy_cap_grid=_deploy_cap(cap),
                torque_cap_dep_grid=tq_d, torque_cap_har_grid=tq_h)


def _solve(rcap=R_BIND, cap=ERS_R26, soc=SOC, torque_kw=None, fixed_pk=None):
    return co.solve_collocation(
        S, KAPPA, THETA, M, MU, Q_L, v_warm=V_WARM, pk_warm=PK_WARM, q_d=Q_D,
        recharge_cap_mj=rcap, ers_abs_cap_kw=cap, soc_window_mj=soc,
        fixed_pk=fixed_pk, max_iter=3000, **_tables(cap, torque_kw))


@pytest.fixture(scope="module")
def bind():
    return _solve(R_BIND)


@pytest.fixture(scope="module")
def slack():
    return _solve(R_SLACK)


# ---- 1. mirrors ---------------------------------------------------------------
@pytest.mark.parametrize("v,theta,fx,pk", [(20.0, 0.0, 5e3, 350.0),
                                          (60.0, 0.03, -2e4, -200.0),
                                          (85.0, -0.02, 1e3, 0.0)])
def test_node_rhs_mirrors_eom(v, theta, fx, pk):
    m_eff = effective_mass(M, 0.0)
    rhs = np.array(ca.DM(co._node_rhs(v, pk, fx, M, m_eff, Q_D, Q_L, C_RR_DEFAULT,
                                      G_STD, theta))).ravel()
    f_res = resistive_force(M, v, theta, Q_D, Q_L, C_RR_DEFAULT, G_STD)
    assert rhs[0] == pytest.approx(dv_ds(v, fx, f_res, m_eff), rel=1e-12)
    assert rhs[1] == pytest.approx(-pk / (1000.0 * v), rel=1e-12)
    assert rhs[2] == pytest.approx(1.0 / v, rel=1e-12)


@pytest.mark.parametrize("v,p_ice,pk", [(30.0, 3e5, 350.0), (80.0, 3.7e5, -150.0)])
def test_drive_force_mirrors_powertrain(v, p_ice, pk):
    got = float(ca.DM(co._drive_force(v, p_ice, pk, 0.95, 0.97)))
    assert got == pytest.approx(drive_force(v, p_ice, pk, 0.95, 0.97), rel=1e-12)


@pytest.mark.parametrize("v,kappa,theta", [(25.0, 0.02, 0.0), (70.0, 0.004, 0.02)])
def test_grip_margin_zero_at_max_long_force(v, kappa, theta):
    fx = max_long_force(M, v, kappa, theta, MU, Q_L, G_STD)
    margin = float(ca.DM(co._grip_sq_margin(M, v, kappa, theta, MU, Q_L, G_STD, fx)))
    assert abs(margin) < 1e-9


# ---- 2. ledger + legality -------------------------------------------------------
def test_binding_solve_converges_and_ledger_closes(bind):
    r = bind
    assert r.success
    assert r.eps_final == pytest.approx(0.3 * (S[1] - S[0]) / 10.0)   # nominal polish
    assert r.E[0] == pytest.approx(SOC, abs=1e-6)                     # full store
    assert r.E.min() >= -1e-6 and r.E.max() <= SOC + 1e-6             # C5.2.9 window
    assert r.E[-1] == pytest.approx(0.0, abs=1e-3)                    # drained (quali)
    assert r.deploy_mj == pytest.approx(r.e_drawdown_mj + r.harvest_mj, abs=0.01)
    assert r.v[-1] == pytest.approx(r.v[0], abs=1e-6)                 # flying lap


def test_power_inside_regulation_caps(bind):
    r = bind
    assert np.abs(r.p_k).max() <= ERS_R26 + TOL_KW                    # C5.2.7
    assert np.all(r.p_k <= np.interp(r.v, V_GRID, _deploy_cap(ERS_R26)) + TOL_KW)
    tq_d = np.interp(r.v, V_GRID, _tables(ERS_R26)["torque_cap_dep_grid"])
    tq_h = np.interp(r.v, V_GRID, _tables(ERS_R26)["torque_cap_har_grid"])
    assert np.all(r.p_k <= tq_d + TOL_KW) and np.all(-r.p_k <= tq_h + TOL_KW)


# ---- 3. binding vs slack recharge cap ---------------------------------------------
def test_binding_cap_used_with_positive_shadow(bind):
    assert bind.harvest_mj == pytest.approx(R_BIND, abs=0.02)         # softplus bias
    assert bind.recharge_shadow_s_per_mj > 0.05


def test_slack_cap_zero_shadow_and_faster_lap(bind, slack):
    assert slack.success
    assert slack.harvest_mj < R_SLACK - 0.1                           # not reached
    assert slack.recharge_shadow_s_per_mj < 1e-3
    assert slack.lap_time_s < bind.lap_time_s                         # monotone in cap


# ---- 4. C4 torque cap enforced when it binds ---------------------------------------
def test_torque_cap_tables_enforced_when_binding():
    r = _solve(torque_kw=150.0)
    assert r.success
    assert r.p_k.max() <= 150.0 + TOL_KW and r.p_k.min() >= -150.0 - TOL_KW
    assert r.p_k.max() > 149.0                                        # actually binds


# ---- 5. rulebook plumbing (step-5 C) -------------------------------------------------
@pytest.mark.parametrize("missing", ["ers_abs_cap_kw", "soc_window_mj"])
def test_rule_values_are_required(missing):
    kw = dict(ers_abs_cap_kw=ERS_R26, soc_window_mj=SOC)
    kw.pop(missing)
    with pytest.raises(TypeError):
        co.solve_collocation(S, KAPPA, THETA, M, MU, Q_L, v_warm=V_WARM,
                             pk_warm=PK_WARM, q_d=Q_D, recharge_cap_mj=R_BIND,
                             **kw, **_tables(ERS_R26))


def test_r27_cap_reaches_solver(bind):
    r = _solve(cap=ERS_R27)
    assert r.success
    assert ERS_R26 + 1.0 < np.abs(r.p_k).max() <= ERS_R27 + TOL_KW    # 375, not 350
    assert bind.p_k.max() <= ERS_R26 + TOL_KW


# ---- 6. fixed-deploy validation leg ---------------------------------------------------
def test_fixed_deploy_leg_stays_pinned():
    pin = np.full_like(S, 50.0)
    r = _solve(fixed_pk=pin)
    assert r.success
    np.testing.assert_allclose(r.p_k, pin, atol=1e-6)
    assert np.isnan(r.recharge_shadow_s_per_mj)


# ---- 7. regression -------------------------------------------------------------------
def test_binding_lap_regression(bind):
    assert bind.lap_time_s == pytest.approx(LAP_BIND_REF, abs=TOL_LAP)

# ---- 8. envelope mode (D-A, Option B) ------------------------------------------------
N_INT = len(S) - 1
W_ALL = np.arange(N_INT)              # whole loop = one straight, apex to apex, here
DT_A, DT_B = 0.10, 0.20               # s; two budgets for monotonicity + dual check
BRACKET_MS = 0.5                      # m/s; min shift either side of the reference peak
TOL_BUDGET = 1e-5                     # s; budget satisfaction at convergence


def _env(ref, sense, dT, eps=None, **over):
    kw = dict(v_warm=V_WARM, pk_warm=PK_WARM, q_d=Q_D, recharge_cap_mj=R_BIND,
              ers_abs_cap_kw=ERS_R26, soc_window_mj=SOC, max_iter=3000,
              **_tables(ERS_R26))
    kw.update(over)
    spec = co.EnvelopeSpec(W_ALL, sense, ref.j_reg + dT,
                           ref.eps_final if eps is None else eps)
    return co.solve_collocation(S, KAPPA, THETA, M, MU, Q_L, warm=ref,
                                envelope=spec, **kw)


@pytest.fixture(scope="module")
def env(bind):
    return {(sd, dT): _env(bind, sd, dT) for sd in ("max", "min")
            for dT in (DT_A, DT_B)}


def test_default_path_reports_new_fields(bind):
    assert bind.p_km is not None and len(bind.p_km) == N_INT
    assert bind.f_xm is not None and len(bind.f_xm) == N_INT
    assert bind.envelope_sense is None
    assert np.isnan(bind.budget_dual) and np.isnan(bind.phi_exact_ms)


def test_jreg_ledger(bind):
    seq = np.empty(2 * N_INT + 1)
    seq[0:2 * N_INT:2] = bind.p_k[:N_INT]
    seq[1:2 * N_INT:2] = bind.p_km
    seq[-1] = bind.p_k[-1]
    reg = np.sum((np.diff(seq) / co.PK_REF_KW) ** 2)
    assert bind.reg_penalty == pytest.approx(reg, rel=1e-12)
    assert bind.j_reg == pytest.approx(bind.lap_time_s
                                       + bind.eps_final * bind.reg_penalty, rel=1e-12)


@pytest.mark.parametrize("sense", ["max", "min"])
@pytest.mark.parametrize("dT", [DT_A, DT_B])
def test_envelope_budget_binds_and_legal(bind, env, sense, dT):
    r = env[(sense, dT)]
    assert r.success and r.envelope_sense == sense
    assert r.eps_final == bind.eps_final
    assert abs(r.j_reg - (bind.j_reg + dT)) < TOL_BUDGET          # binds, not slack
    dep = np.interp(r.v, V_GRID, _deploy_cap(ERS_R26))
    assert (r.p_k <= dep + TOL_KW).all()
    assert (np.abs(r.p_k) <= ERS_R26 + TOL_KW).all()
    assert r.E.min() >= -1e-6 and r.E.max() <= SOC + 1e-6
    assert r.harvest_mj <= R_BIND + 0.05
    assert r.phi_exact_ms == pytest.approx(r.v[W_ALL].max(), abs=1e-12)


def test_envelope_brackets_reference(bind, env):
    v_ref = bind.v[W_ALL].max()
    assert env[("max", DT_A)].phi_exact_ms >= v_ref + BRACKET_MS
    assert env[("min", DT_A)].phi_exact_ms <= v_ref - BRACKET_MS


def test_envelope_monotone_in_budget(env):
    assert env[("max", DT_B)].phi_exact_ms > env[("max", DT_A)].phi_exact_ms
    assert env[("min", DT_B)].phi_exact_ms < env[("min", DT_A)].phi_exact_ms


@pytest.mark.parametrize("sense", ["max", "min"])
def test_budget_dual_matches_slope(env, sense):
    a, b = env[(sense, DT_A)], env[(sense, DT_B)]
    slope = abs(b.phi_exact_ms - a.phi_exact_ms) / (DT_B - DT_A)
    lo, hi = sorted((a.budget_dual, b.budget_dual))
    assert lo <= slope <= hi                    # envelope theorem, concave phi*(dT)


def test_envelope_rejects_incomparable_eps(bind):
    with pytest.raises(ValueError, match="eps"):
        _env(bind, "max", DT_A, eps=bind.eps_final * 10.0)


def test_envelope_guards():
    spec = co.EnvelopeSpec(W_ALL, "max", 30.0, 0.024)
    base = dict(v_warm=V_WARM, pk_warm=PK_WARM, q_d=Q_D, recharge_cap_mj=R_BIND,
                ers_abs_cap_kw=ERS_R26, soc_window_mj=SOC, **_tables(ERS_R26))
    with pytest.raises(ValueError, match="warm"):
        co.solve_collocation(S, KAPPA, THETA, M, MU, Q_L, envelope=spec, **base)
    with pytest.raises(ValueError):
        co.solve_collocation(S, KAPPA, THETA, M, MU, Q_L, envelope=co.EnvelopeSpec(
            W_ALL, "sideways", 30.0, 0.024), warm=_DummyWarm(), **base)


class _DummyWarm:
    p_km = np.zeros(N_INT)
    eps_final = 0.024