"""Seeded virtual cohort generator linking the glucose twin to renal outcomes.

Subjects are drawn by jittering one of the three phenotype parameter sets from
:mod:`glucose_model`. Each subject is simulated through an oral glucose
tolerance test, an estimated HbA1c is derived from the resulting mean glucose,
and that HbA1c feeds the renal decline model. This makes the renal projection a
downstream consequence of the mechanistic model rather than an independent
draw.

Every subject is synthetic. No real person is represented.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .glucose_model import TwinParameters, phenotype, simulate_ogtt
from .indices import OgttIndices, describe
from .renal import RenalRiskFactors, RenalTrajectory, estimate_hba1c, project

MASTER_SEED = 20260101

PHENOTYPE_MIX: tuple[tuple[str, float], ...] = (
    ("healthy", 0.30),
    ("prediabetes", 0.35),
    ("type2", 0.35),
)


@dataclass(frozen=True)
class VirtualSubject:
    """One simulated subject.

    Attributes:
        subject_id: Synthetic identifier, always ``SIM``-prefixed.
        phenotype: ``healthy``, ``prediabetes`` or ``type2``.
        params: Individualised glucose-insulin parameters.
        systolic_bp_mmhg: Systolic blood pressure.
        uacr_mg_g: Urine albumin-to-creatinine ratio, mg/g.
        baseline_egfr: eGFR at year zero, mL/min/1.73 m^2.
        treated: Whether renoprotective therapy is simulated.
    """

    subject_id: str
    phenotype: str
    params: TwinParameters
    systolic_bp_mmhg: float
    uacr_mg_g: float
    baseline_egfr: float
    treated: bool


@dataclass(frozen=True)
class SubjectOutcome:
    """Simulated outcome for one subject.

    Attributes:
        subject: The subject simulated.
        indices: Oral glucose tolerance test indices.
        mean_daily_glucose: Proxy mean daily glucose, mg/dL.
        hba1c_pct: Estimated HbA1c from that mean glucose.
        trajectory: Projected renal trajectory.
    """

    subject: VirtualSubject
    indices: OgttIndices
    mean_daily_glucose: float
    hba1c_pct: float
    trajectory: RenalTrajectory


def _lognormal(rng: np.random.Generator, value: float, cv: float) -> float:
    sigma = np.sqrt(np.log(1.0 + cv**2))
    return float(value * rng.lognormal(mean=-0.5 * sigma**2, sigma=sigma))


def generate_cohort(n: int = 120, seed: int = MASTER_SEED) -> list[VirtualSubject]:
    """Draw a virtual cohort.

    Between-subject variability is lognormal on strictly positive parameters,
    which keeps every draw physiologically admissible.

    Args:
        n: Number of subjects.
        seed: Seed controlling every draw.

    Returns:
        A list of :class:`VirtualSubject`, deterministic for a given seed.
    """
    rng = np.random.default_rng(seed)
    labels = [name for name, _ in PHENOTYPE_MIX]
    weights = np.array([w for _, w in PHENOTYPE_MIX], dtype=float)
    weights = weights / weights.sum()
    subjects: list[VirtualSubject] = []

    for i in range(n):
        name = labels[int(rng.choice(len(labels), p=weights))]
        base = phenotype(name)
        params = base.with_changes(
            body_weight_kg=_lognormal(rng, base.body_weight_kg, 0.14),
            p1=_lognormal(rng, base.p1, 0.20),
            p2=_lognormal(rng, base.p2, 0.18),
            p3=_lognormal(rng, base.p3, 0.30),
            gamma=_lognormal(rng, base.gamma, 0.25),
            glucose_basal=_lognormal(rng, base.glucose_basal, 0.07),
            insulin_basal=_lognormal(rng, base.insulin_basal, 0.22),
        )
        burden = {"healthy": 0.0, "prediabetes": 1.0, "type2": 2.0}[name]
        subjects.append(
            VirtualSubject(
                subject_id=f"SIMSUB{i:04d}",
                phenotype=name,
                params=params,
                systolic_bp_mmhg=float(np.clip(rng.normal(118 + 8 * burden, 11.0), 95.0, 185.0)),
                uacr_mg_g=float(np.clip(_lognormal(rng, 8.0 * (3.0**burden), 1.1), 2.0, 2500.0)),
                baseline_egfr=float(np.clip(rng.normal(99.0 - 7.0 * burden, 12.0), 25.0, 140.0)),
                treated=bool(rng.random() < 0.5),
            )
        )
    return subjects


def mean_daily_glucose(simulation_time: np.ndarray, glucose: np.ndarray) -> float:
    """Proxy for mean daily glucose from a single tolerance test.

    The fasting level is weighted most of the day and the post-challenge
    excursion contributes a fixed fraction:
    ``fasting + 0.35 * mean(glucose - fasting)``. This is a didactic
    simplification by the author, not a validated conversion.
    """
    g = np.asarray(glucose, float)
    fasting = float(g[0])
    excursion = float(np.trapezoid(g - fasting, np.asarray(simulation_time, float)))
    span = float(simulation_time[-1] - simulation_time[0])
    return fasting + 0.35 * excursion / span


def simulate_subject(subject: VirtualSubject, horizon_years: float = 10.0) -> SubjectOutcome:
    """Run the full pipeline for one subject: OGTT, HbA1c, renal projection."""
    sim = simulate_ogtt(subject.params)
    indices = describe(sim)
    mdg = mean_daily_glucose(sim.time_min, sim.glucose)
    hba1c = estimate_hba1c(mdg)
    trajectory = project(
        RenalRiskFactors(
            baseline_egfr=subject.baseline_egfr,
            hba1c_pct=hba1c,
            systolic_bp_mmhg=subject.systolic_bp_mmhg,
            uacr_mg_g=subject.uacr_mg_g,
            treated=subject.treated,
        ),
        horizon_years=horizon_years,
    )
    return SubjectOutcome(
        subject=subject,
        indices=indices,
        mean_daily_glucose=mdg,
        hba1c_pct=hba1c,
        trajectory=trajectory,
    )


def simulate_cohort(
    n: int = 120, seed: int = MASTER_SEED, horizon_years: float = 10.0
) -> list[SubjectOutcome]:
    """Generate and simulate a whole virtual cohort."""
    return [simulate_subject(s, horizon_years) for s in generate_cohort(n, seed)]
