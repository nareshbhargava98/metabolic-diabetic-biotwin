"""Invariant and known-answer checks for the glucose-insulin ODE system."""

from __future__ import annotations

import numpy as np
import pytest

from metabolic_diabetic_biotwin import glucose_model as gm
from metabolic_diabetic_biotwin.indices import describe


def test_fasting_state_is_an_exact_steady_state(healthy):
    sim = gm.simulate(healthy, glucose_dose_mg=0.0, duration_min=600.0)
    assert np.allclose(sim.glucose, healthy.glucose_basal, atol=1e-6)
    assert np.allclose(sim.insulin, healthy.insulin_basal, atol=1e-6)
    assert np.allclose(sim.remote_insulin, 0.0, atol=1e-9)
    assert np.allclose(sim.appearance, 0.0, atol=1e-12)


def test_all_states_stay_non_negative(ogtt):
    for name, values in zip(gm.STATE_NAMES, ogtt.states):
        assert np.all(values >= -1e-9), f"state {name} went negative"
    assert np.all(ogtt.appearance >= -1e-12)


def test_gut_compartments_conserve_the_oral_load(healthy):
    dose = 75_000.0
    sim = gm.simulate(healthy, glucose_dose_mg=dose, duration_min=1500.0, n_points=3001)
    total = sim.q_stomach + sim.q_gut
    assert total[0] == pytest.approx(dose)
    assert np.all(np.diff(total) <= 1e-6)
    absorbed = float(np.trapezoid(sim.appearance, sim.time_min))
    assert absorbed == pytest.approx(healthy.f_abs * dose, rel=2e-3)
    assert total[-1] < dose * 1e-6


def test_stomach_emptying_follows_the_analytic_exponential(healthy):
    dose = 50_000.0
    sim = gm.simulate(healthy, glucose_dose_mg=dose, duration_min=180.0)
    analytic = dose * np.exp(-healthy.k_sto * sim.time_min)
    assert np.allclose(sim.q_stomach, analytic, rtol=1e-6, atol=1e-6)


def test_glucose_rises_then_returns_towards_baseline(ogtt, healthy):
    assert ogtt.glucose.max() > healthy.glucose_basal + 40.0
    assert 20.0 < float(ogtt.time_min[int(np.argmax(ogtt.glucose))]) < 90.0
    assert abs(ogtt.glucose[-1] - healthy.glucose_basal) < 20.0
    assert ogtt.insulin.max() > healthy.insulin_basal


def test_phenotypes_are_ordered_by_tolerance_and_sensitivity():
    results = {}
    for name in ("healthy", "prediabetes", "type2"):
        params = gm.phenotype(name)
        results[name] = (describe(gm.simulate_ogtt(params)), params)
    g120 = [results[n][0].glucose_120_min for n in ("healthy", "prediabetes", "type2")]
    si = [results[n][1].insulin_sensitivity for n in ("healthy", "prediabetes", "type2")]
    auc = [results[n][0].glucose_auc for n in ("healthy", "prediabetes", "type2")]
    homa = [results[n][0].homa_ir for n in ("healthy", "prediabetes", "type2")]
    assert g120[0] < g120[1] < g120[2]
    assert si[0] > si[1] > si[2]
    assert auc[0] < auc[1] < auc[2]
    assert homa[0] < homa[1] < homa[2]
    assert g120[0] < 140.0 < g120[2]


def test_higher_insulin_sensitivity_lowers_the_glucose_excursion(healthy):
    previous = None
    for scale in (0.5, 1.0, 2.0, 4.0):
        sim = gm.simulate_ogtt(healthy.with_changes(p3=healthy.p3 * scale))
        auc = describe(sim).glucose_auc
        if previous is not None:
            assert auc < previous
        previous = auc


def test_slower_gastric_emptying_lowers_and_delays_the_peak(healthy):
    fast = gm.simulate_ogtt(healthy)
    slow = gm.simulate_ogtt(healthy.with_changes(k_sto=healthy.k_sto * 0.5))
    assert slow.glucose.max() < fast.glucose.max()
    assert slow.time_min[int(np.argmax(slow.glucose))] > fast.time_min[int(np.argmax(fast.glucose))]


def test_result_is_insensitive_to_solver_tolerance(healthy):
    loose = gm.simulate_ogtt(healthy, rtol=1e-6, atol=1e-8)
    tight = gm.simulate_ogtt(healthy, rtol=1e-11, atol=1e-13)
    assert np.allclose(loose.glucose, tight.glucose, rtol=1e-4, atol=1e-3)


def test_derived_properties_and_interpolation(healthy, ogtt):
    assert healthy.vg_dl == pytest.approx(healthy.vg_dl_per_kg * healthy.body_weight_kg)
    assert healthy.threshold == healthy.glucose_basal
    assert healthy.insulin_sensitivity == pytest.approx(healthy.p3 / healthy.p2)
    assert healthy.glucose_effectiveness == healthy.p1
    snapshot = ogtt.at(120.0)
    assert snapshot["G"] == pytest.approx(float(np.interp(120.0, ogtt.time_min, ogtt.glucose)))
    assert set(snapshot) == {"G", "X", "I", "Ra"}


def test_invalid_inputs_are_rejected(healthy):
    with pytest.raises(ValueError):
        gm.simulate(healthy, glucose_dose_mg=-1.0)
    with pytest.raises(ValueError):
        gm.simulate(healthy, duration_min=0.0)
    with pytest.raises(KeyError):
        gm.phenotype("unknown-phenotype")
