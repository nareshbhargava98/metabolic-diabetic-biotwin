"""Minimal-model style glucose-insulin ordinary differential equation system.

The structure follows the classical intravenous glucose minimal model of
Bergman and colleagues (1979, 1981), extended in two standard ways:

* an **oral absorption chain** (stomach -> gut -> plasma appearance) so that an
  oral glucose tolerance test can be simulated rather than a bolus injection;
  and
* a **beta-cell secretion equation** with a static (proportional) and a
  dynamic (derivative) component, after the proportional-derivative
  description of insulin secretion.

State vector, in order:

====  ========================  ==================
Idx   State                     Unit
====  ========================  ==================
0     ``G``   plasma glucose    mg/dL
1     ``X``   remote insulin    1/min
2     ``I``   plasma insulin    microU/mL
3     ``Qsto`` stomach glucose  mg
4     ``Qgut`` gut glucose      mg
====  ========================  ==================

Equations:

``dG/dt  = -(p1 + X) * G + p1 * Gb + Ra(t) / Vg``
``dX/dt  = -p2 * X + p3 * (I - Ib)``
``dI/dt  = -n * (I - Ib) + gamma * max(G - h, 0) + kd * max(dG/dt, 0)``
``dQsto/dt = -k_sto * Qsto``
``dQgut/dt = k_sto * Qsto - k_abs * Qgut``
``Ra(t)  = f_abs * k_abs * Qgut``

The minimal-model insulin sensitivity index is ``SI = p3 / p2`` and glucose
effectiveness is ``SG = p1``.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Sequence

import numpy as np
from scipy.integrate import solve_ivp

STATE_NAMES: tuple[str, ...] = ("G", "X", "I", "Qsto", "Qgut")


@dataclass(frozen=True)
class TwinParameters:
    """Physiological parameters of the glucose-insulin twin.

    Attributes:
        body_weight_kg: Body weight, used for the glucose distribution volume.
        vg_dl_per_kg: Glucose distribution volume per kilogram, dL/kg.
        p1: Glucose effectiveness ``SG``, 1/min.
        p2: Rate constant of remote insulin action, 1/min.
        p3: Insulin action gain, mL/(microU x min^2).
        n: Insulin fractional clearance, 1/min.
        gamma: Static beta-cell responsivity, (microU/mL)/(mg/dL)/min.
        kd: Dynamic (derivative) beta-cell responsivity, (microU/mL)/(mg/dL).
        glucose_basal: Fasting plasma glucose ``Gb``, mg/dL.
        insulin_basal: Fasting plasma insulin ``Ib``, microU/mL.
        secretion_threshold: Glucose threshold ``h`` for secretion, mg/dL;
            ``None`` means use ``glucose_basal`` so the fasting state is an
            exact steady state.
        k_sto: Gastric emptying rate constant, 1/min.
        k_abs: Intestinal absorption rate constant, 1/min.
        f_abs: Fraction of the oral load reaching the systemic circulation.
    """

    body_weight_kg: float = 78.0
    vg_dl_per_kg: float = 1.7
    p1: float = 0.040
    p2: float = 0.020
    p3: float = 1.8e-5
    n: float = 0.20
    gamma: float = 0.110
    kd: float = 0.70
    glucose_basal: float = 92.0
    insulin_basal: float = 9.0
    secretion_threshold: float | None = None
    k_sto: float = 0.040
    k_abs: float = 0.060
    f_abs: float = 0.50

    @property
    def vg_dl(self) -> float:
        """Glucose distribution volume in dL."""
        return self.vg_dl_per_kg * self.body_weight_kg

    @property
    def threshold(self) -> float:
        """Effective secretion threshold ``h`` in mg/dL."""
        return self.glucose_basal if self.secretion_threshold is None else self.secretion_threshold

    @property
    def insulin_sensitivity(self) -> float:
        """Minimal-model insulin sensitivity index ``SI = p3 / p2``.

        Units: ``(mL/microU)/min``.
        """
        return self.p3 / self.p2

    @property
    def glucose_effectiveness(self) -> float:
        """Glucose effectiveness ``SG = p1``, 1/min."""
        return self.p1

    def with_changes(self, **changes: float) -> "TwinParameters":
        """Return a copy with the given fields replaced."""
        return replace(self, **changes)


@dataclass(frozen=True)
class Simulation:
    """Result of an ODE simulation on a fixed output grid.

    Attributes:
        time_min: Output times in minutes.
        glucose: Plasma glucose, mg/dL.
        remote_insulin: Remote insulin action ``X``, 1/min.
        insulin: Plasma insulin, microU/mL.
        q_stomach: Glucose remaining in the stomach, mg.
        q_gut: Glucose in the gut compartment, mg.
        appearance: Rate of glucose appearance ``Ra``, mg/min.
        parameters: Parameters used for the run.
    """

    time_min: np.ndarray
    glucose: np.ndarray
    remote_insulin: np.ndarray
    insulin: np.ndarray
    q_stomach: np.ndarray
    q_gut: np.ndarray
    appearance: np.ndarray
    parameters: TwinParameters

    @property
    def states(self) -> np.ndarray:
        """All five states stacked as ``(5, n_times)``."""
        return np.vstack(
            [self.glucose, self.remote_insulin, self.insulin, self.q_stomach, self.q_gut]
        )

    def at(self, minute: float) -> dict[str, float]:
        """Linearly interpolate every state at one time point."""
        return {
            "G": float(np.interp(minute, self.time_min, self.glucose)),
            "X": float(np.interp(minute, self.time_min, self.remote_insulin)),
            "I": float(np.interp(minute, self.time_min, self.insulin)),
            "Ra": float(np.interp(minute, self.time_min, self.appearance)),
        }


def _derivatives(state: Sequence[float], params: TwinParameters) -> np.ndarray:
    g, x, ins, q_sto, q_gut = state
    ra = params.f_abs * params.k_abs * q_gut
    dg = -(params.p1 + x) * g + params.p1 * params.glucose_basal + ra / params.vg_dl
    dx = -params.p2 * x + params.p3 * (ins - params.insulin_basal)
    secretion = params.gamma * max(g - params.threshold, 0.0) + params.kd * max(dg, 0.0)
    di = -params.n * (ins - params.insulin_basal) + secretion
    dq_sto = -params.k_sto * q_sto
    dq_gut = params.k_sto * q_sto - params.k_abs * q_gut
    return np.array([dg, dx, di, dq_sto, dq_gut], dtype=float)


def simulate(
    params: TwinParameters,
    glucose_dose_mg: float = 75_000.0,
    duration_min: float = 240.0,
    n_points: int = 241,
    rtol: float = 1e-8,
    atol: float = 1e-10,
) -> Simulation:
    """Integrate the twin over a single oral challenge.

    Args:
        params: Physiological parameters.
        glucose_dose_mg: Oral glucose load in mg (75 g = ``75_000``). Zero
            gives a pure fasting simulation.
        duration_min: Simulation horizon in minutes.
        n_points: Number of equally spaced output points.
        rtol: Relative solver tolerance passed to ``solve_ivp``.
        atol: Absolute solver tolerance.

    Returns:
        A :class:`Simulation`.

    Raises:
        ValueError: If the dose or duration is negative.
        RuntimeError: If the solver fails to converge.
    """
    if glucose_dose_mg < 0 or duration_min <= 0:
        raise ValueError("dose must be non-negative and duration positive")

    y0 = np.array(
        [params.glucose_basal, 0.0, params.insulin_basal, float(glucose_dose_mg), 0.0]
    )
    t_eval = np.linspace(0.0, duration_min, int(n_points))
    solution = solve_ivp(
        lambda _t, y: _derivatives(y, params),
        (0.0, duration_min),
        y0,
        t_eval=t_eval,
        method="LSODA",
        rtol=rtol,
        atol=atol,
    )
    if not solution.success:  # pragma: no cover - solver failure path
        raise RuntimeError(f"ODE integration failed: {solution.message}")

    g, x, ins, q_sto, q_gut = solution.y
    return Simulation(
        time_min=solution.t,
        glucose=g,
        remote_insulin=x,
        insulin=ins,
        q_stomach=q_sto,
        q_gut=q_gut,
        appearance=params.f_abs * params.k_abs * q_gut,
        parameters=params,
    )


def simulate_ogtt(params: TwinParameters, grams: float = 75.0, **kwargs: float) -> Simulation:
    """Simulate a standard oral glucose tolerance test.

    Args:
        params: Physiological parameters.
        grams: Oral glucose load in grams (75 g is the standard test).
        **kwargs: Forwarded to :func:`simulate`.

    Returns:
        A :class:`Simulation` over the requested horizon.
    """
    return simulate(params, glucose_dose_mg=grams * 1000.0, **kwargs)


def phenotype(name: str) -> TwinParameters:
    """Return parameters for one of three simulated metabolic phenotypes.

    Args:
        name: ``"healthy"``, ``"prediabetes"`` or ``"type2"``.

    Returns:
        Parameters whose insulin sensitivity and beta-cell responsivity are
        progressively reduced across the three labels.

    Raises:
        KeyError: If the phenotype is unknown.
    """
    table: dict[str, TwinParameters] = {
        "healthy": TwinParameters(),
        "prediabetes": TwinParameters(
            p1=0.024, p3=6.0e-6, gamma=0.055, kd=0.35,
            glucose_basal=104.0, insulin_basal=13.0, body_weight_kg=88.0,
        ),
        "type2": TwinParameters(
            p1=0.016, p3=2.6e-6, gamma=0.030, kd=0.18,
            glucose_basal=132.0, insulin_basal=17.0, body_weight_kg=95.0,
            k_sto=0.034,
        ),
    }
    if name not in table:
        raise KeyError(f"unknown phenotype '{name}'; expected one of {sorted(table)}")
    return table[name]
