"""Derived indices from a simulated oral glucose tolerance test.

Two kinds of quantity are produced:

* **Descriptive indices** computed directly from the glucose and insulin
  curves: incremental area under the curve by the trapezoidal rule, the
  two-hour glucose value, the peak and the time to peak, and the fasting-state
  index ``HOMA-IR = (G0 * I0) / 405`` (Matthews and colleagues, 1985).
* **Model-based insulin sensitivity**: the minimal-model index ``SI = p3 / p2``
  recovered by fitting the glucose equation to the observed glucose curve while
  using the observed insulin curve as a forcing input. This is the standard
  identification strategy for the glucose minimal model and is solved here with
  ``scipy.optimize.least_squares``.

All inputs are simulated.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from .glucose_model import Simulation, TwinParameters


@dataclass(frozen=True)
class OgttIndices:
    """Descriptive summary of a simulated oral glucose tolerance test.

    Attributes:
        fasting_glucose: Glucose at time zero, mg/dL.
        fasting_insulin: Insulin at time zero, microU/mL.
        peak_glucose: Maximum glucose, mg/dL.
        time_to_peak_min: Time of the glucose maximum, minutes.
        glucose_120_min: Glucose at 120 minutes, mg/dL.
        glucose_auc: Incremental glucose area above baseline, mg/dL x min.
        insulin_auc: Incremental insulin area above baseline, microU/mL x min.
        homa_ir: Fasting insulin resistance index.
        disposition_proxy: Product of the model sensitivity index and the
            incremental insulin area, a dimensionless beta-cell compensation
            proxy in the spirit of the disposition index.
    """

    fasting_glucose: float
    fasting_insulin: float
    peak_glucose: float
    time_to_peak_min: float
    glucose_120_min: float
    glucose_auc: float
    insulin_auc: float
    homa_ir: float
    disposition_proxy: float


@dataclass(frozen=True)
class SensitivityFit:
    """Minimal-model parameters recovered from a glucose curve.

    Attributes:
        sg: Fitted glucose effectiveness, 1/min.
        p2: Fitted remote-insulin rate constant, 1/min.
        p3: Fitted insulin action gain, mL/(microU x min^2).
        si: Insulin sensitivity index ``p3 / p2``, (mL/microU)/min.
        rmse: Root mean squared glucose residual, mg/dL.
        success: Whether the optimiser reported convergence.
    """

    sg: float
    p2: float
    p3: float
    si: float
    rmse: float
    success: bool


def incremental_auc(time_min: np.ndarray, values: np.ndarray, baseline: float | None = None) -> float:
    """Trapezoidal area of a curve above its baseline.

    Args:
        time_min: Strictly increasing time grid.
        values: Curve values on that grid.
        baseline: Reference level; defaults to the first value.

    Returns:
        The incremental area; negative excursions reduce it.
    """
    base = float(values[0]) if baseline is None else float(baseline)
    return float(np.trapezoid(np.asarray(values, float) - base, np.asarray(time_min, float)))


def homa_ir(fasting_glucose: float, fasting_insulin: float) -> float:
    """Fasting insulin-resistance index ``(G0 * I0) / 405`` for mg/dL glucose."""
    return float(fasting_glucose * fasting_insulin / 405.0)


def describe(simulation: Simulation, si: float | None = None) -> OgttIndices:
    """Compute descriptive indices from a simulated test.

    Args:
        simulation: A completed simulation covering at least 120 minutes.
        si: Optional model-based sensitivity index used for the disposition
            proxy; defaults to the generating parameters' ``SI``.

    Returns:
        An :class:`OgttIndices` record.
    """
    t = simulation.time_min
    g = simulation.glucose
    ins = simulation.insulin
    peak_idx = int(np.argmax(g))
    sensitivity = simulation.parameters.insulin_sensitivity if si is None else si
    ins_auc = incremental_auc(t, ins)
    return OgttIndices(
        fasting_glucose=float(g[0]),
        fasting_insulin=float(ins[0]),
        peak_glucose=float(g[peak_idx]),
        time_to_peak_min=float(t[peak_idx]),
        glucose_120_min=float(np.interp(120.0, t, g)),
        glucose_auc=incremental_auc(t, g),
        insulin_auc=ins_auc,
        homa_ir=homa_ir(float(g[0]), float(ins[0])),
        disposition_proxy=float(sensitivity * ins_auc),
    )


def _predict_glucose(
    theta: np.ndarray,
    time_min: np.ndarray,
    insulin_at: callable,
    appearance_at: callable,
    glucose_basal: float,
    insulin_basal: float,
    vg_dl: float,
) -> np.ndarray:
    sg, p2, p3 = theta

    def rhs(t: float, y: np.ndarray) -> list[float]:
        g, x = y
        dg = -(sg + x) * g + sg * glucose_basal + appearance_at(t) / vg_dl
        dx = -p2 * x + p3 * (insulin_at(t) - insulin_basal)
        return [dg, dx]

    sol = solve_ivp(
        rhs,
        (float(time_min[0]), float(time_min[-1])),
        [glucose_basal, 0.0],
        t_eval=time_min,
        method="LSODA",
        rtol=1e-9,
        atol=1e-11,
    )
    if not sol.success:  # pragma: no cover - solver failure path
        return np.full_like(time_min, 1e6)
    return sol.y[0]


def estimate_insulin_sensitivity(
    time_min: np.ndarray,
    glucose: np.ndarray,
    insulin: np.ndarray,
    appearance: np.ndarray,
    params: TwinParameters,
) -> SensitivityFit:
    """Identify ``SG``, ``p2`` and ``p3`` from a glucose curve.

    The measured insulin curve and the glucose appearance rate are treated as
    known inputs, which is what makes the glucose minimal model identifiable
    from a single test. Parameters are bounded to physiologically plausible
    ranges and estimated by trust-region least squares.

    Args:
        time_min: Sample times, minutes.
        glucose: Observed glucose, mg/dL.
        insulin: Observed insulin, microU/mL.
        appearance: Glucose appearance rate ``Ra``, mg/min.
        params: Parameters supplying ``Gb``, ``Ib`` and the distribution volume.

    Returns:
        A :class:`SensitivityFit`.

    Raises:
        ValueError: If fewer than six samples are supplied.
    """
    t = np.asarray(time_min, float)
    g = np.asarray(glucose, float)
    if t.size < 6:
        raise ValueError("at least six samples are required to identify three parameters")

    insulin_at = lambda tau: float(np.interp(tau, t, np.asarray(insulin, float)))  # noqa: E731
    appearance_at = lambda tau: float(np.interp(tau, t, np.asarray(appearance, float)))  # noqa: E731

    def residual(theta: np.ndarray) -> np.ndarray:
        return _predict_glucose(
            theta, t, insulin_at, appearance_at,
            params.glucose_basal, params.insulin_basal, params.vg_dl,
        ) - g

    result = least_squares(
        residual,
        x0=np.array([0.02, 0.02, 5e-6]),
        bounds=(np.array([1e-4, 1e-4, 1e-8]), np.array([0.2, 0.5, 1e-3])),
        x_scale=np.array([0.02, 0.02, 5e-6]),
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
    )
    sg, p2, p3 = (float(v) for v in result.x)
    rmse = float(np.sqrt(np.mean(result.fun**2)))
    return SensitivityFit(sg=sg, p2=p2, p3=p3, si=p3 / p2, rmse=rmse, success=bool(result.success))
