---
name: identify-insulin-sensitivity
description: Recover minimal-model parameters SG, p2 and p3 from a glucose curve by least-squares identification and report the insulin sensitivity index with its residual error.
---

# Identify insulin sensitivity

Use when a glucose and insulin time course exists and the question is how
sensitive the subject is to insulin.

## Inputs

- Sample times in minutes (at least six).
- Glucose in mg/dL and insulin in microU/mL on the same grid.
- Glucose appearance rate `Ra` in mg/min, or the oral dose and absorption
  parameters needed to compute it.
- Fasting values `Gb`, `Ib` and the distribution volume.

## Procedure

1. Treat insulin and `Ra` as known forcing inputs; this is what makes the
   glucose minimal model identifiable from a single test.
2. Call `indices.estimate_insulin_sensitivity(...)`.
3. Reject the fit if `success` is false, if the residual RMSE is large relative
   to assay noise, or if a parameter sits on its bound.
4. Report `SG`, `p2`, `p3`, `SI = p3/p2` and the RMSE.
5. Validate the pipeline on a noiseless simulation first: the recovered `SI`
   must match the generating value to within a few percent.

## Commands

```bash
biotwin-report ogtt
python -m pytest -q tests/test_indices.py
```

## Output contract

```
SG   = ... 1/min
p2   = ... 1/min
p3   = ... mL/(microU x min^2)
SI   = ... (mL/microU)/min
RMSE = ... mg/dL
```

## Guardrails

- A parameter resting on a bound is not an estimate; say so.
- Sparse or noisy sampling widens the uncertainty on `p2` far more than on
  `SI`; report that rather than a single decimal-heavy number.
- Never present an identified `SI` as a diagnosis.
