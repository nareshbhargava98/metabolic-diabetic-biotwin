"""Checks for the incretin pharmacokinetic and pharmacodynamic module."""

from __future__ import annotations

import numpy as np
import pytest

from metabolic_diabetic_biotwin import glucose_model as gm
from metabolic_diabetic_biotwin import incretin


def test_effect_fraction_is_a_bounded_emax_term():
    pd = incretin.IncretinPD()
    assert incretin.effect_fraction(0.0, pd) == 0.0
    assert incretin.effect_fraction(pd.ec50_ng_ml, pd) == pytest.approx(0.5)
    assert incretin.effect_fraction(-5.0, pd) == 0.0
    assert incretin.effect_fraction(1e9, pd) == pytest.approx(1.0, abs=1e-6)
    values = [incretin.effect_fraction(c, pd) for c in (1, 10, 50, 200)]
    assert all(b > a for a, b in zip(values, values[1:]))


def test_modulation_moves_every_parameter_in_the_expected_direction():
    base = gm.phenotype("type2")
    unchanged = incretin.modulate(base, 0.0)
    assert unchanged == base
    treated = incretin.modulate(base, 60.0)
    assert treated.gamma > base.gamma
    assert treated.kd > base.kd
    assert treated.k_sto < base.k_sto
    assert treated.p3 > base.p3
    assert treated.glucose_basal == base.glucose_basal
    assert treated.k_sto > 0.0


def test_pk_half_life_and_accumulation():
    pk = incretin.IncretinPK()
    assert pk.half_life_h == pytest.approx(np.log(2) / pk.ke)
    regimen = incretin.DoseRegimen("weekly", 1.0)
    time_h, conc = incretin.simulate_pk(regimen, pk)
    assert time_h[0] == 0.0
    assert time_h[-1] == pytest.approx(regimen.interval_h * regimen.n_doses)
    assert np.all(conc >= 0.0)
    first_peak = conc[time_h <= regimen.interval_h].max()
    last_peak = conc[time_h >= time_h[-1] - regimen.interval_h].max()
    assert last_peak > first_peak  # accumulation towards steady state


def test_steady_state_exposure_matches_the_analytic_average():
    pk = incretin.IncretinPK()
    dose = 1.0
    regimen = incretin.DoseRegimen("weekly", dose, n_doses=20)
    c_avg, c_max = incretin.steady_state_exposure(regimen, pk)
    # At steady state, Cavg = F * D / (CL * tau) with CL = ke * Vd.
    analytic = (
        pk.bioavailability * dose * 1000.0 / (pk.ke * pk.vd_l * regimen.interval_h)
    )
    assert c_avg == pytest.approx(analytic, rel=0.02)
    assert c_max > c_avg > 0.0


def test_exposure_scales_linearly_with_dose():
    low, _ = incretin.steady_state_exposure(incretin.DoseRegimen("a", 0.5))
    high, _ = incretin.steady_state_exposure(incretin.DoseRegimen("b", 2.0))
    assert high == pytest.approx(4.0 * low, rel=1e-6)


def test_dose_response_is_monotone_and_reduces_glucose():
    params = gm.phenotype("type2")
    outcomes = incretin.compare_regimens(params)
    assert outcomes[0].regimen.dose_mg == 0.0
    assert outcomes[0].delta_glucose_120 == pytest.approx(0.0)
    assert outcomes[0].delta_auc_pct == pytest.approx(0.0)
    g120 = [o.glucose_120_min for o in outcomes]
    peaks = [o.peak_glucose for o in outcomes]
    assert all(b < a for a, b in zip(g120, g120[1:]))
    assert all(b < a for a, b in zip(peaks, peaks[1:]))
    assert outcomes[-1].delta_auc_pct < -5.0
    assert all(o.glucose_120_min > 0.0 for o in outcomes)


def test_treated_simulation_preserves_model_invariants():
    params = gm.phenotype("type2")
    sim = incretin.simulate_treated_ogtt(params, 80.0)
    assert np.all(sim.glucose > 0.0)
    assert np.all(sim.insulin > 0.0)
    assert np.all(sim.q_gut >= -1e-9)
    assert sim.glucose[0] == pytest.approx(params.glucose_basal)
