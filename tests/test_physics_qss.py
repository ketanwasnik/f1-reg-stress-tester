"""Three-pass QSS solver tests (physics/qss.py).

Pure analytic ground truth (Rule 28): a skidpad equilibrium, a drag-limited top
speed, and a closed-loop with a hairpin for periodicity / ordering / the deploy
mask. No I/O, no data, no plotting -- the solver is deterministic, so expected
values are pre-registered here (Rule 25) and the user runs pytest locally.
"""
import numpy as np

from stresstest.physics import qss
from stresstest.physics.eom import resistive_force
from stresstest.physics.grip import apex_speed, max_long_force

M, MU, Q_L = 770.0, 1.657, 3.323
G = 9.81


def test_build_uniform_grid_closes_the_loop():
    s, ds = qss.build_uniform_grid(1000.0, 2.0)
    assert len(s) == 500
    assert s[0] == 0.0
    assert abs(ds - 2.0) < 1e-9
    assert abs((s[-1] + ds) - 1000.0) < 1e-9        # last node + ds wraps to 0


def test_skidpad_settles_to_the_steady_corner_equilibrium():
    # On a sustained constant-radius corner the car cannot hold the pure-lateral
    # apex (F_x = 0): holding speed needs longitudinal force for drag, which the
    # friction circle has none of at the exact limit. It settles just below v1,
    # where the spare longitudinal grip exactly balances resistance.
    R, q_d = 100.0, 0.75
    s, _ = qss.build_uniform_grid(2.0 * np.pi * R, 2.0)
    kappa = np.full_like(s, 1.0 / R)
    theta = np.zeros_like(s)
    res = qss.solve_qss(s, kappa, theta, M, MU, Q_L, q_d,
                        drive_force_at=lambda v, i: 1e9)   # grip, not power, caps
    v1 = float(apex_speed(M, 1.0 / R, 0.0, MU, Q_L))
    vstar = res.v.max()
    assert res.converged
    assert vstar <= v1 + 1e-9                     # never above the lateral cap
    assert (v1 - vstar) / v1 < 0.03               # within ~1% of it
    bal = (max_long_force(M, vstar, 1.0 / R, 0.0, MU, Q_L)
           - resistive_force(M, vstar, 0.0, q_d, Q_L, 0.012))
    assert abs(bal) < 50.0                        # grip_long balances resistance


def test_straight_reaches_the_drag_limited_top_speed():
    # Constant wheel power P on a straight -> v asymptotes to the root of
    # P/v = q_d v^2 + c_rr (m g + q_l v^2). This is the mechanism that closes
    # the drag fit at the real speed trap.
    P, q_d, c_rr = 600e3, 0.75, 0.012
    s, _ = qss.build_uniform_grid(6000.0, 2.0)
    z = np.zeros_like(s)
    res = qss.solve_qss(s, z, z, M, MU, Q_L, q_d,
                        drive_force_at=lambda v, i: P / max(v, 1.0),
                        c_rr=c_rr, v_ceiling=200.0)
    lo, hi = 10.0, 200.0
    fres = lambda v: q_d * v * v + c_rr * (M * G + Q_L * v * v)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if P / mid - fres(mid) > 0:
            lo = mid
        else:
            hi = mid
    v_top = 0.5 * (lo + hi)
    assert res.converged
    assert abs(res.v.max() - v_top) < 0.3


def _loop():
    s, _ = qss.build_uniform_grid(2000.0, 2.0)
    kappa = np.where((s > 900) & (s < 1100), 1.0 / 40.0, 0.0)
    theta = np.zeros_like(s)
    res = qss.solve_qss(s, kappa, theta, M, MU, Q_L, 0.75,
                        drive_force_at=lambda v, i: min(650e3 / max(v, 1.0), 5.0e4),
                        deploy_dc_at=lambda v, i: 350.0, v_ceiling=110.0)
    return s, res


def test_closed_loop_is_periodic_and_ordered():
    s, res = _loop()
    assert res.converged
    assert abs(res.v[0] - res.v[-1]) < 0.5                 # seam continuity
    assert np.all(res.v2 <= res.v1 + 1e-9)                 # forward under ceiling
    assert np.all(res.v3 <= res.v2 + 1e-9)                 # backward under forward
    assert np.all(res.v <= res.v1 + 1e-9)


def test_hairpin_apex_is_grip_limited_and_gets_no_deploy():
    s, res = _loop()
    incorner = (s > 900) & (s < 1100)
    apex = float(apex_speed(M, 1.0 / 40.0, 0.0, MU, Q_L))
    assert (apex - res.v[incorner].min()) / apex < 0.05    # apex at the grip cap
    assert res.deploy_kw[incorner].max() == 0.0            # no deploy in the corner
    assert res.deploy_mask.sum() > 0                       # but deploying elsewhere


def test_nonconvergence_raises_not_returns_a_silent_lap():
    # One loop is not enough to propagate the seam on a loop with a slow corner,
    # so max_loops=1 must raise rather than return a non-converged profile.
    s, _ = qss.build_uniform_grid(2000.0, 2.0)
    kappa = np.where((s > 900) & (s < 1100), 1.0 / 40.0, 0.0)
    z = np.zeros_like(s)
    try:
        qss.solve_qss(s, kappa, z, M, MU, Q_L, 0.75,
                      drive_force_at=lambda v, i: min(650e3 / max(v, 1.0), 5.0e4),
                      v_ceiling=110.0, max_loops=1)
    except ValueError:
        return
    raise AssertionError("expected ValueError on non-convergence")