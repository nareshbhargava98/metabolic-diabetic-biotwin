"""Renal-function submodule: eGFR trajectories and nephropathy staging.

Staging uses the published, openly specified categories that underpin routine
chronic kidney disease classification:

* **GFR categories** G1 to G5 at the standard cut-points 90, 60, 45, 30 and 15
  mL/min/1.73 m^2.
* **Albuminuria categories** A1, A2 and A3 at urine albumin-to-creatinine
  ratios of 30 and 300 mg/g.
* A combined risk label derived from those two category grids.

The decline model itself is a transparent linear-slope model: a baseline
annual slope modified additively by glycaemic burden, systolic blood pressure
and albuminuria, with a multiplicative treatment effect. It is a didactic
construction by the author, not a published risk equation, and is labelled as
such wherever it is reported.

All subjects are simulated.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

#: GFR category lower bounds in mL/min/1.73 m^2, highest category first.
GFR_CATEGORIES: tuple[tuple[str, float, str], ...] = (
    ("G1", 90.0, "normal or high"),
    ("G2", 60.0, "mildly decreased"),
    ("G3a", 45.0, "mildly to moderately decreased"),
    ("G3b", 30.0, "moderately to severely decreased"),
    ("G4", 15.0, "severely decreased"),
    ("G5", 0.0, "kidney failure"),
)

#: Albuminuria category upper bounds in mg/g.
ALBUMINURIA_CATEGORIES: tuple[tuple[str, float, str], ...] = (
    ("A1", 30.0, "normal to mildly increased"),
    ("A2", 300.0, "moderately increased"),
    ("A3", float("inf"), "severely increased"),
)

_RISK_GRID: dict[tuple[str, str], str] = {
    ("G1", "A1"): "low", ("G1", "A2"): "moderate", ("G1", "A3"): "high",
    ("G2", "A1"): "low", ("G2", "A2"): "moderate", ("G2", "A3"): "high",
    ("G3a", "A1"): "moderate", ("G3a", "A2"): "high", ("G3a", "A3"): "very high",
    ("G3b", "A1"): "high", ("G3b", "A2"): "very high", ("G3b", "A3"): "very high",
    ("G4", "A1"): "very high", ("G4", "A2"): "very high", ("G4", "A3"): "very high",
    ("G5", "A1"): "very high", ("G5", "A2"): "very high", ("G5", "A3"): "very high",
}

RISK_ORDER: tuple[str, ...] = ("low", "moderate", "high", "very high")


@dataclass(frozen=True)
class RenalRiskFactors:
    """Per-subject inputs to the decline model.

    Attributes:
        baseline_egfr: eGFR at year zero, mL/min/1.73 m^2.
        hba1c_pct: Glycated haemoglobin, percent.
        systolic_bp_mmhg: Systolic blood pressure, mmHg.
        uacr_mg_g: Urine albumin-to-creatinine ratio, mg/g.
        treated: Whether a renoprotective therapy effect is applied.
    """

    baseline_egfr: float
    hba1c_pct: float
    systolic_bp_mmhg: float
    uacr_mg_g: float
    treated: bool = False


@dataclass(frozen=True)
class RenalTrajectory:
    """Simulated eGFR trajectory and its staging.

    Attributes:
        years: Time grid in years.
        egfr: eGFR values on that grid, mL/min/1.73 m^2.
        slope_per_year: Annual decline (negative = losing function).
        gfr_stage: GFR category at the final time point.
        albuminuria_stage: Albuminuria category.
        risk_label: Combined risk label from the two categories.
        years_to_g3a: Years until eGFR first falls below 60, or ``inf``.
        years_to_g4: Years until eGFR first falls below 30, or ``inf``.
    """

    years: np.ndarray
    egfr: np.ndarray
    slope_per_year: float
    gfr_stage: str
    albuminuria_stage: str
    risk_label: str
    years_to_g3a: float
    years_to_g4: float


def gfr_stage(egfr: float) -> str:
    """Return the GFR category label for an eGFR value."""
    for label, lower, _ in GFR_CATEGORIES:
        if egfr >= lower:
            return label
    return "G5"  # pragma: no cover - unreachable, G5 lower bound is 0


def albuminuria_stage(uacr_mg_g: float) -> str:
    """Return the albuminuria category label for a UACR value."""
    for label, upper, _ in ALBUMINURIA_CATEGORIES:
        if uacr_mg_g < upper:
            return label
    return "A3"  # pragma: no cover - inf upper bound makes this unreachable


def risk_label(egfr: float, uacr_mg_g: float) -> str:
    """Combined risk label from the GFR and albuminuria categories."""
    return _RISK_GRID[(gfr_stage(egfr), albuminuria_stage(uacr_mg_g))]


def estimate_hba1c(mean_glucose_mg_dl: float) -> float:
    """Convert mean plasma glucose to estimated HbA1c.

    Uses the linear relation between mean glucose and HbA1c reported by the
    A1c-Derived Average Glucose study group (Nathan and colleagues, 2008):
    ``HbA1c (%) = (mean glucose + 46.7) / 28.7`` for glucose in mg/dL.
    """
    return float((mean_glucose_mg_dl + 46.7) / 28.7)


def annual_slope(factors: RenalRiskFactors) -> float:
    """Annual eGFR slope in mL/min/1.73 m^2 per year.

    The construction is additive and deliberately simple:

    ``slope = -0.9 - 0.75*(HbA1c - 7) - 0.45*(SBP - 130)/10
              - 1.6*log10(max(UACR, 30)/30)``

    with a 35 percent attenuation when ``treated`` is set, and a floor so that
    the projected slope is never better than -0.2 per year. The first term is an
    age-related background decline; the remainder are the three classical
    modifiable drivers of diabetic kidney disease progression. Albuminuria
    below the A2 threshold of 30 mg/g contributes nothing.

    Returns:
        A value that is negative for declining function.
    """
    slope = (
        -0.90
        - 0.75 * (factors.hba1c_pct - 7.0)
        - 0.45 * (factors.systolic_bp_mmhg - 130.0) / 10.0
        - 1.60 * np.log10(max(factors.uacr_mg_g, 30.0) / 30.0)
    )
    slope = min(slope, -0.20)
    if factors.treated:
        slope *= 0.65
    return float(slope)


def _first_crossing(years: np.ndarray, egfr: np.ndarray, threshold: float) -> float:
    below = np.flatnonzero(egfr < threshold)
    if below.size == 0:
        return float("inf")
    idx = int(below[0])
    if idx == 0:
        return float(years[0])
    y0, y1 = years[idx - 1], years[idx]
    e0, e1 = egfr[idx - 1], egfr[idx]
    if e0 == e1:  # pragma: no cover - flat segment cannot cross
        return float(y1)
    return float(y0 + (threshold - e0) * (y1 - y0) / (e1 - e0))


def project(
    factors: RenalRiskFactors, horizon_years: float = 10.0, n_points: int = 121
) -> RenalTrajectory:
    """Project an eGFR trajectory and stage it.

    Args:
        factors: Subject risk factors.
        horizon_years: Projection horizon.
        n_points: Number of grid points.

    Returns:
        A :class:`RenalTrajectory`. eGFR is floored at 4 mL/min/1.73 m^2 so the
        trajectory stays physiologically interpretable instead of going
        negative.

    Raises:
        ValueError: If the baseline eGFR is not positive.
    """
    if factors.baseline_egfr <= 0:
        raise ValueError("baseline eGFR must be positive")
    years = np.linspace(0.0, float(horizon_years), int(n_points))
    slope = annual_slope(factors)
    egfr = np.maximum(factors.baseline_egfr + slope * years, 4.0)
    final = float(egfr[-1])
    return RenalTrajectory(
        years=years,
        egfr=egfr,
        slope_per_year=slope,
        gfr_stage=gfr_stage(final),
        albuminuria_stage=albuminuria_stage(factors.uacr_mg_g),
        risk_label=risk_label(final, factors.uacr_mg_g),
        years_to_g3a=_first_crossing(years, egfr, 60.0),
        years_to_g4=_first_crossing(years, egfr, 30.0),
    )


def stage_distribution(trajectories: list[RenalTrajectory]) -> dict[str, int]:
    """Count subjects per GFR category, ordered from G1 to G5."""
    counts = {label: 0 for label, _, _ in GFR_CATEGORIES}
    for traj in trajectories:
        counts[traj.gfr_stage] += 1
    return counts


def risk_distribution(trajectories: list[RenalTrajectory]) -> dict[str, int]:
    """Count subjects per combined risk label, ordered low to very high."""
    counts = {label: 0 for label in RISK_ORDER}
    for traj in trajectories:
        counts[traj.risk_label] += 1
    return counts
