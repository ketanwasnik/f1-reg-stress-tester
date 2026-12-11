"""grip_check_melbourne.py pure helpers: residual, apex speed, verdict."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import grip_check_melbourne as gc  # noqa: E402

M, MU, QL, G = 772.0, 1.657, 3.332, 9.80665


def test_apex_speed_has_zero_residual():
    kap, th = np.array([1 / 40.0, 1 / 80.0, 1 / 120.0]), np.zeros(3)
    v = gc.apex_speed(kap, th, M, MU, QL, G)
    assert np.all(np.isfinite(v))
    assert np.allclose(gc.residuals(v, kap, th, M, MU, QL, G), 0.0, atol=1e-6)


def test_apex_speed_nan_where_downforce_outgrows_the_turn():
    kap = np.array([MU * QL / M * 0.5])           # m|kappa| < mu q_l: never limits
    assert np.isnan(gc.apex_speed(kap, np.zeros(1), M, MU, QL, G)[0])


def test_residual_sign():
    kap, th = np.array([1 / 100.0]), np.zeros(1)
    v0 = gc.apex_speed(kap, th, M, MU, QL, G)
    assert gc.residuals(1.05 * v0, kap, th, M, MU, QL, G)[0] > 0   # faster than the car can
    assert gc.residuals(0.95 * v0, kap, th, M, MU, QL, G)[0] < 0


def test_verdict_rules():
    k = gc.verdict(6, 4.5, 4.2, 3.4, 0.3, 3.332, 2e3, 1.5e3)
    assert all(k[n] for n in ("K1", "G1", "G2", "T1", "T2")) and k["transfer_stands"]
    assert not gc.verdict(6, 4.5, 4.2, 4.1, 0.3, 3.332, 2e3, 1.5e3)["transfer_stands"]  # T1
    assert not gc.verdict(6, 4.5, 4.2, 3.4, 0.3, 3.332, 3.1e3, 1.5e3)["transfer_stands"]  # T2
    k = gc.verdict(2, 7.0, 6.6, 3.4, 0.3, 3.332, 2e3, 1.5e3)
    assert not (k["K1"] or k["G1"] or k["G2"])


def test_rms():
    assert gc.rms([3.0, -4.0]) == pytest.approx(np.sqrt(12.5))