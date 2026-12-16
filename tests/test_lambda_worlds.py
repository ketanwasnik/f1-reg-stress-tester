"""Lambda worlds: interior points of the bracket line (world/circuits.py)."""
import pytest

from stresstest.world.circuits import (CIRCUITS, LAMBDAS, WORLDS, bracket_line,
                                       bracket_world, check_results_dir, get_circuit,
                                       results_root)

# Hand-computed before the code: q_slow + lam (q_fast - q_slow), mu likewise.
EXPECTED = {
    ("suzuka", "lam25"): (0.820975, 1.0),
    ("suzuka", "lam50"): (0.707250, 1.0),
    ("suzuka", "lam75"): (0.593525, 1.0),
    ("monza", "lam25"): (0.561225, 0.95),
    ("monza", "lam50"): (0.491350, 1.00),
    ("monza", "lam75"): (0.421475, 1.05),
}


def test_grid_is_the_registered_one():
    assert LAMBDAS == {"lam25": 0.25, "lam50": 0.5, "lam75": 0.75}
    assert WORLDS == ("fast", "slow")
    assert not set(LAMBDAS) & set(WORLDS)


@pytest.mark.parametrize("key,world", sorted(EXPECTED))
def test_values_match_hand_computation(key, world):
    w = bracket_world(get_circuit(key), world)
    q, mu = EXPECTED[(key, world)]
    assert w["name"] == world
    assert w["q_d"] == pytest.approx(q, abs=1e-12)
    assert w["mu_scale"] == pytest.approx(mu, abs=1e-12)


@pytest.mark.parametrize("key", ["suzuka", "monza"])
def test_line_ends_are_the_frozen_worlds(key):
    c = get_circuit(key)
    slow, fast = bracket_world(c, "slow"), bracket_world(c, "fast")
    for f in ("q_d", "mu_scale"):
        assert bracket_line((slow[f], fast[f]), 0.0) == slow[f]
        assert bracket_line((slow[f], fast[f]), 1.0) == fast[f]


@pytest.mark.parametrize("key", ["suzuka", "monza"])
def test_monotone_between_the_ends(key):
    c = get_circuit(key)
    names = ["slow", "lam25", "lam50", "lam75", "fast"]
    q = [bracket_world(c, n)["q_d"] for n in names]
    mu = [bracket_world(c, n)["mu_scale"] for n in names]
    assert all(a > b for a, b in zip(q, q[1:]))
    assert all(a <= b for a, b in zip(mu, mu[1:]))


def test_frozen_worlds_unchanged():
    m, s = get_circuit("monza"), get_circuit("suzuka")
    assert bracket_world(m, "fast") == dict(name="fast", q_d=0.3516, mu_scale=1.1)
    assert bracket_world(m, "slow") == dict(name="slow", q_d=0.6311, mu_scale=0.9)
    assert bracket_world(s, "fast") == dict(name="fast", q_d=0.4798, mu_scale=1.0)
    assert bracket_world(s, "slow") == dict(name="slow", q_d=0.9347, mu_scale=1.0)


@pytest.mark.parametrize("bad", ["lam0", "lam100", "lam33", "0.5", "Lam50", ""])
def test_unregistered_names_refused(bad):
    with pytest.raises(ValueError):
        bracket_world(get_circuit("monza"), bad)


def test_melbourne_has_no_lambda_worlds():
    with pytest.raises(ValueError, match="no lambda worlds"):
        bracket_world(get_circuit("melbourne"), "lam50")
    assert set(CIRCUITS) >= {"suzuka", "monza", "melbourne"}


def test_folders_and_guard(tmp_path):
    m = get_circuit("monza")
    own = results_root(tmp_path, m, "lam50")
    assert own == tmp_path / "monza" / "lam50"
    check_results_dir(own / "R26-X", tmp_path, m, "lam50")
    with pytest.raises(ValueError):
        check_results_dir(tmp_path / "monza" / "slow" / "R26-X", tmp_path, m, "lam50")
    with pytest.raises(ValueError):
        check_results_dir(tmp_path / "monza" / "lam25" / "R26-X", tmp_path, m, "lam50")