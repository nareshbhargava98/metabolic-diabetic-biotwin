"""Incretin / GLP-1 receptor agonist effect module.

The drug effect is layered on the base twin as a **parameter modulation**
rather than as new state equations, which is the usual way a pharmacodynamic
effect is attached to a mechanistic physiological model.

Pharmacokinetics: a one-compartment model with first-order subcutaneous
absorption and first-order elimination, simulated over repeated doses until a
steady dosing interval is reached.

Pharmacodynamics: three documented classes of incretin effect, each driven by
the same fractional Emax (Hill with slope 1) term ``E = C / (EC50 + C)``:

1. enhanced glucose-dependent beta-cell responsivity (``gamma``, ``kd`` up);
2. slowed gastric emptying (``k_sto`` down);
3. improved insulin sensitivity, consistent with weight loss (``p3`` up).

Every number here is simulated. No real product, formulation, dose or
proprietary parameter set is represented.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

from .glucose_model import Simulation, TwinParameters, simulate_ogtt


@dataclass(frozen=True)
class IncretinPK:
    """One-compartment subcutaneous pharmacokinetic parameters.

    Attributes:
        ka: First-order absorption rate constant, 1/h.
        ke: First-order elimination rate constant, 1/h.
        vd_l: Apparent volume of distribution, L.
        bioavailability: Fraction of the dose absorbed.
    """

    ka: float = 0.030
    ke: float = 0.0087
    vd_l: float = 12.0
    bioavailability: float = 0.80

    @property
    def half_life_h(self) -> float:
        """Terminal half-life in hours."""
        return float(np.log(2.0) / self.ke)


@dataclass(frozen=True)
class IncretinPD:
    """Pharmacodynamic parameters of the incretin effect.

    Attributes:
        ec50_ng_ml: Concentration producing half the maximum effect, ng/mL.
        emax_secretion: Maximum fractional increase in beta-cell responsivity.
        emax_emptying: Maximum fractional reduction in gastric emptying.
        emax_sensitivity: Maximum fractional increase in insulin action gain.
    """

    ec50_ng_ml: float = 40.0
    emax_secretion: float = 1.10
    emax_emptying: float = 0.55
    emax_sensitivity: float = 0.45


@dataclass(frozen=True)
class DoseRegimen:
    """A repeated subcutaneous dosing regimen.

    Attributes:
        label: Human-readable regimen name.
        dose_mg: Amount per administration, mg.
        interval_h: Dosing interval, hours (168 = once weekly).
        n_doses: Number of administrations simulated.
    """

    label: str
    dose_mg: float
    interval_h: float = 168.0
    n_doses: int = 8


@dataclass(frozen=True)
class RegimenOutcome:
    """Simulated outcome of one regimen.

    Attributes:
        regimen: The regimen evaluated.
        c_avg_ng_ml: Average concentration over the final dosing interval.
        c_max_ng_ml: Maximum concentration over the final dosing interval.
        effect_fraction: Fractional Emax term at ``c_avg_ng_ml``.
        peak_glucose: Peak glucose during the simulated test, mg/dL.
        glucose_120_min: Glucose at 120 minutes, mg/dL.
        glucose_auc: Incremental glucose area, mg/dL x min.
        delta_glucose_120: Change in 120-minute glucose versus no drug, mg/dL.
        delta_auc_pct: Percent change in incremental glucose area versus no drug.
    """

    regimen: DoseRegimen
    c_avg_ng_ml: float
    c_max_ng_ml: float
    effect_fraction: float
    peak_glucose: float
    glucose_120_min: float
    glucose_auc: float
    delta_glucose_120: float
    delta_auc_pct: float


def simulate_pk(
    regimen: DoseRegimen, pk: IncretinPK | None = None, points_per_interval: int = 169
) -> tuple[np.ndarray, np.ndarray]:
    """Simulate plasma concentration over a repeated dosing regimen.

    Doses are applied by adding to the absorption compartment at each interval
    boundary and restarting the integration, which avoids relying on solver
    event handling for discontinuous inputs.

    Args:
        regimen: Dose, interval and number of administrations.
        pk: Pharmacokinetic parameters.
        points_per_interval: Output resolution within each interval.

    Returns:
        ``(time_h, concentration_ng_ml)`` covering all administrations.
    """
    model = pk or IncretinPK()
    times: list[np.ndarray] = []
    concentrations: list[np.ndarray] = []
    state = np.array([0.0, 0.0])  # [absorption site (mg), central (mg)]
    t0 = 0.0

    def rhs(_t: float, y: np.ndarray) -> list[float]:
        a, c = y
        return [-model.ka * a, model.ka * a - model.ke * c]

    for _ in range(regimen.n_doses):
        state = state + np.array([regimen.dose_mg * model.bioavailability, 0.0])
        grid = np.linspace(t0, t0 + regimen.interval_h, int(points_per_interval))
        sol = solve_ivp(rhs, (grid[0], grid[-1]), state, t_eval=grid, method="LSODA",
                        rtol=1e-9, atol=1e-12)
        if not sol.success:  # pragma: no cover - solver failure path
            raise RuntimeError(f"PK integration failed: {sol.message}")
        times.append(grid)
        # Central amount is in mg and Vd in L, so mg/L = ug/mL; x1000 gives ng/mL.
        concentrations.append(sol.y[1] / model.vd_l * 1000.0)
        state = sol.y[:, -1]
        t0 = grid[-1]

    return np.concatenate(times), np.concatenate(concentrations)


def steady_state_exposure(
    regimen: DoseRegimen, pk: IncretinPK | None = None
) -> tuple[float, float]:
    """Average and maximum concentration over the final dosing interval.

    Returns:
        ``(c_avg, c_max)`` in ng/mL.
    """
    time_h, conc = simulate_pk(regimen, pk)
    start = time_h[-1] - regimen.interval_h
    mask = time_h >= start
    window_t, window_c = time_h[mask], conc[mask]
    c_avg = float(np.trapezoid(window_c, window_t) / (window_t[-1] - window_t[0]))
    return c_avg, float(np.max(window_c))


def effect_fraction(concentration_ng_ml: float, pd: IncretinPD | None = None) -> float:
    """Fractional Emax term ``C / (EC50 + C)``, bounded to [0, 1)."""
    model = pd or IncretinPD()
    c = max(float(concentration_ng_ml), 0.0)
    return float(c / (model.ec50_ng_ml + c))


def modulate(
    params: TwinParameters, concentration_ng_ml: float, pd: IncretinPD | None = None
) -> TwinParameters:
    """Apply the incretin effect to the twin parameters.

    Args:
        params: Untreated parameters.
        concentration_ng_ml: Driving concentration.
        pd: Pharmacodynamic parameters.

    Returns:
        New parameters with increased beta-cell responsivity, reduced gastric
        emptying and increased insulin action. A zero concentration returns an
        unchanged parameter set.
    """
    model = pd or IncretinPD()
    e = effect_fraction(concentration_ng_ml, model)
    return params.with_changes(
        gamma=params.gamma * (1.0 + model.emax_secretion * e),
        kd=params.kd * (1.0 + model.emax_secretion * e),
        k_sto=params.k_sto * (1.0 - model.emax_emptying * e),
        p3=params.p3 * (1.0 + model.emax_sensitivity * e),
    )


def simulate_treated_ogtt(
    params: TwinParameters,
    concentration_ng_ml: float,
    pd: IncretinPD | None = None,
    **kwargs: float,
) -> Simulation:
    """Run an oral glucose tolerance test under a given drug concentration."""
    return simulate_ogtt(modulate(params, concentration_ng_ml, pd), **kwargs)


def default_regimens() -> list[DoseRegimen]:
    """Four simulated weekly regimens spanning no treatment to a high dose."""
    return [
        DoseRegimen("no treatment", 0.0),
        DoseRegimen("low weekly", 0.5),
        DoseRegimen("mid weekly", 1.0),
        DoseRegimen("high weekly", 2.0),
    ]


def compare_regimens(
    params: TwinParameters,
    regimens: list[DoseRegimen] | None = None,
    pk: IncretinPK | None = None,
    pd: IncretinPD | None = None,
    duration_min: float = 240.0,
) -> list[RegimenOutcome]:
    """Compare oral glucose tolerance across dose regimens.

    The first regimen in the list is used as the untreated reference for the
    reported deltas, so it should carry a zero dose.

    Args:
        params: Untreated twin parameters.
        regimens: Regimens to evaluate; defaults to :func:`default_regimens`.
        pk: Pharmacokinetic parameters.
        pd: Pharmacodynamic parameters.
        duration_min: Test horizon.

    Returns:
        One :class:`RegimenOutcome` per regimen, in input order.
    """
    from .indices import incremental_auc

    items = regimens if regimens is not None else default_regimens()
    outcomes: list[RegimenOutcome] = []
    reference_120: float | None = None
    reference_auc: float | None = None

    for regimen in items:
        if regimen.dose_mg <= 0:
            c_avg = c_max = 0.0
        else:
            c_avg, c_max = steady_state_exposure(regimen, pk)
        sim = simulate_treated_ogtt(params, c_avg, pd, duration_min=duration_min)
        g120 = float(np.interp(120.0, sim.time_min, sim.glucose))
        auc = incremental_auc(sim.time_min, sim.glucose)
        if reference_120 is None:
            reference_120, reference_auc = g120, auc
        delta_auc_pct = (
            100.0 * (auc - reference_auc) / abs(reference_auc) if reference_auc else 0.0
        )
        outcomes.append(
            RegimenOutcome(
                regimen=regimen,
                c_avg_ng_ml=c_avg,
                c_max_ng_ml=c_max,
                effect_fraction=effect_fraction(c_avg, pd),
                peak_glucose=float(np.max(sim.glucose)),
                glucose_120_min=g120,
                glucose_auc=auc,
                delta_glucose_120=g120 - reference_120,
                delta_auc_pct=float(delta_auc_pct),
            )
        )
    return outcomes
