"""Tests for the energy ledger (ES window + recharge budget + SoC integrator).

resolve_* tests read the REAL rulebook via the loader; the integrator and
feasibility tests use constant-power cases with hand-derived, pre-registered
values.
"""

import numpy as np
import pytest

from stresstest.physics import ledger
from stresstest.physics.ledger import EnergyLedger
from stresstest.rulebook.loader import load_rulebook


def _ledger(window=4.0, recharge=9.0, cap=350.0):
    # synthetic ledger: arbitrary values for the integrator / feasibility tests
    return EnergyLedger(window_mj=window, recharge_mj=recharge, ersk_cap_kw=cap,
                        recharge_case="base", overtake_bonus=True)


# --- resolve_ledger (real rulebook) ----------------------------------------

def test_resolve_r26_quali_default_no_bonus():
    # Qualifying is an LTCS: no C5.2.10 iii bonus (B7.2.1 b iii / b v)
    L = ledger.resolve_ledger(load_rulebook("r26"))
    assert L.window_mj == pytest.approx(4.0)       # C5.2.9 R26
    assert L.recharge_mj == pytest.approx(8.5)      # C5.2.10 base, no +0.5
    assert L.overtake_bonus is False
    assert L.ersk_cap_kw == pytest.approx(350.0)    # C5.2.7 R26


def test_resolve_ttcs_bonus_explicit():
    # the +0.5 MJ stays available for a TTCS lap with Overtake activated (b v)
    L = ledger.resolve_ledger(load_rulebook("r26"), overtake_bonus=True)
    assert L.recharge_mj == pytest.approx(9.0)


def test_resolve_r27_window_and_cap():
    L = ledger.resolve_ledger(load_rulebook("r27"))
    assert L.window_mj == pytest.approx(4.5)        # C5.2.9 R27
    assert L.recharge_mj == pytest.approx(8.5)      # base 8.5, no quali bonus
    assert L.ersk_cap_kw == pytest.approx(375.0)    # C5.2.7 R27


def test_resolve_recharge_cases():
    rb = load_rulebook("r26")
    assert ledger.resolve_ledger(rb, "reduced_i").recharge_mj == pytest.approx(7.0)
    assert ledger.resolve_ledger(rb, "quali_floor_ii").recharge_mj == pytest.approx(4.0)
    assert ledger.resolve_ledger(rb, overtake_bonus=True).recharge_mj == pytest.approx(9.0)


def test_resolve_bad_case_raises():
    with pytest.raises(ValueError):
        ledger.resolve_ledger(load_rulebook("r26"), recharge_case="nope")


# --- energy integral -------------------------------------------------------

def test_energy_constant_power():
    # P=350 kW, v=50 m/s, 5000 m: int(P/v)ds = 350/50/1000 * 5000 = 35 MJ
    s = np.linspace(0, 5000, 201)
    p = np.full_like(s, 350.0)
    v = np.full_like(s, 50.0)
    assert ledger.energy_mj(p, v, s) == pytest.approx(35.0)


def test_energy_equals_power_times_time():
    # cross-check via E = P * t, t = distance / v = 5000/50 = 100 s
    s = np.linspace(0, 5000, 201)
    p = np.full_like(s, 350.0)
    v = np.full_like(s, 50.0)
    assert ledger.energy_mj(p, v, s) == pytest.approx(350.0 * 100.0 / 1000.0)


# --- soc trajectory --------------------------------------------------------

def test_soc_linear_decrease_on_constant_deploy():
    # E0=10, deploy 100 kW, no recharge, v=50, 2000 m -> dE = -100/50/1000*2000 = -4
    s = np.linspace(0, 2000, 201)
    dep = np.full_like(s, 100.0)
    rec = np.zeros_like(s)
    E = ledger.soc_trajectory_mj(10.0, dep, rec, np.full_like(s, 50.0), s)
    assert E[0] == pytest.approx(10.0)
    assert E[-1] == pytest.approx(6.0)
    assert E[len(E) // 2] == pytest.approx(8.0, abs=0.05)


def test_soc_excursion_value():
    s = np.linspace(0, 2000, 201)
    dep = np.full_like(s, 100.0)
    rec = np.zeros_like(s)
    E = ledger.soc_trajectory_mj(10.0, dep, rec, np.full_like(s, 50.0), s)
    assert ledger.soc_excursion_mj(E) == pytest.approx(4.0)


# --- full-deploy a-priori --------------------------------------------------

def test_full_deploy_seconds_default_cap():
    # 9.0 MJ / 350 kW = 25.714 s
    assert ledger.full_deploy_seconds(_ledger()) == pytest.approx(9000.0 / 350.0)


def test_full_deploy_seconds_explicit_power():
    assert ledger.full_deploy_seconds(_ledger(), deploy_kw=250.0) == pytest.approx(36.0)


def test_full_deploy_aprioiri_cases_from_rulebook():
    rb = load_rulebook("r26")
    secs = {c: ledger.full_deploy_seconds(ledger.resolve_ledger(rb, c))
            for c in ledger.RECHARGE_CASES}
    assert secs["base"] == pytest.approx(8500.0 / 350.0, abs=0.1)          # ~24.3
    assert secs["reduced_i"] == pytest.approx(7000.0 / 350.0, abs=0.1)     # 20.0
    assert secs["quali_floor_ii"] == pytest.approx(4000.0 / 350.0, abs=0.1)  # ~11.4


# --- feasibility diagnostics (Rule 12) -------------------------------------

def test_feasibility_window_boundary():
    L = _ledger(window=4.0)
    E_ok = np.array([10.0, 8.0, 6.0, 8.0, 10.0])       # excursion 4.0 == window
    E_bad = np.array([10.0, 7.0, 5.0, 8.0, 10.0])      # excursion 5.0 > window
    assert ledger.feasibility(L, E_ok, 5.0)["window_ok"]
    assert not ledger.feasibility(L, E_bad, 5.0)["window_ok"]


def test_feasibility_periodicity():
    L = _ledger()
    E_closed = np.array([10.0, 8.0, 10.0])
    E_open = np.array([10.0, 8.0, 7.0])
    assert ledger.feasibility(L, E_closed, 5.0)["periodic_ok"]
    assert not ledger.feasibility(L, E_open, 5.0)["periodic_ok"]


def test_feasibility_budget():
    L = _ledger(recharge=9.0)
    E = np.array([10.0, 9.0, 10.0])
    assert ledger.feasibility(L, E, 9.0)["budget_ok"]
    assert not ledger.feasibility(L, E, 9.01)["budget_ok"]


def test_feasibility_all_ok():
    L = _ledger(window=4.0, recharge=9.0)
    E = np.array([10.0, 8.0, 6.0, 8.0, 10.0])          # excursion 4.0, closed
    assert ledger.feasibility(L, E, 8.5)["all_ok"]