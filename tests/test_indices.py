"""Checks for derived indices and minimal-model parameter identification."""

from __future__ import annotations

import numpy as np
import pytest

from metabolic_diabetic_biotwin import glucose_model as gm
from metabolic_diabetic_biotwin import indices


def test_incremental_auc_known_answers():
    t = np.linspace(0.0, 10.0, 11)
    assert indices.incremental_auc(t, np.full_like(t, 5.0)) == pytest.approx(0.0)
    # Triangle rising from 0 to 10 over 10 minutes has area 50.
    assert indices.incremental_auc(t, t) == pytest.approx(50.0)
    assert indices.incremental_auc(t, t, baseline=-5.0) == pytest.approx(100.0)
    assert indices.incremental_auc(t, -t) == pytest.approx(-50.0)


def test_homa_ir_matches_its_definition():
    assert indices.homa_ir(90.0, 4.5) == pytest.approx(90.0 * 4.5 / 405.0)
    assert indices.homa_ir(90.0, 4.5) == pytest.approx(1.0)
    assert indices.homa_ir(180.0, 9.0) == pytest.approx(4.0)


def test_describe_matches_the_underlying_curves(ogtt):
    result = indices.describe(ogtt)
    assert result.fasting_glucose == pytest.approx(ogtt.glucose[0])
    assert result.peak_glucose == pytest.approx(ogtt.glucose.max())
    assert result.glucose_120_min == pytest.approx(
        float(np.interp(120.0, ogtt.time_min, ogtt.glucose))
    )
    assert result.glucose_auc > 0.0
    assert result.insulin_auc > 0.0
    assert result.disposition_proxy == pytest.approx(
        ogtt.parameters.insulin_sensitivity * result.insulin_auc
    )


def test_minimal_model_identification_recovers_the_true_parameters():
    params = gm.phenotype("prediabetes")
    sim = gm.simulate_ogtt(params)
    fit = indices.estimate_insulin_sensitivity(
        sim.time_min, sim.glucose, sim.insulin, sim.appearance, params
    )
    assert fit.success
    assert fit.rmse < 0.5
    assert fit.sg == pytest.approx(params.p1, rel=0.05)
    assert fit.p2 == pytest.approx(params.p2, rel=0.10)
    assert fit.si == pytest.approx(params.insulin_sensitivity, rel=0.05)


def test_identification_is_robust_to_measurement_noise():
    params = gm.phenotype("healthy")
    sim = gm.simulate_ogtt(params, n_points=49)
    rng = np.random.default_rng(404)
    noisy = sim.glucose + rng.normal(0.0, 2.0, size=sim.glucose.shape)
    fit = indices.estimate_insulin_sensitivity(
        sim.time_min, noisy, sim.insulin, sim.appearance, params
    )
    assert fit.si == pytest.approx(params.insulin_sensitivity, rel=0.25)
    assert fit.si > 0.0


def test_identification_orders_the_phenotypes():
    estimates = []
    for name in ("healthy", "prediabetes", "type2"):
        params = gm.phenotype(name)
        sim = gm.simulate_ogtt(params)
        fit = indices.estimate_insulin_sensitivity(
            sim.time_min, sim.glucose, sim.insulin, sim.appearance, params
        )
        estimates.append(fit.si)
    assert estimates[0] > estimates[1] > estimates[2] > 0.0


def test_identification_requires_enough_samples():
    params = gm.phenotype("healthy")
    with pytest.raises(ValueError):
        indices.estimate_insulin_sensitivity(
            np.arange(4.0), np.ones(4), np.ones(4), np.zeros(4), params
        )
