---
name: validate-model-invariants
description: Run the structural and numerical invariant checks that must hold before any simulated number from the twin is reported or committed.
---

# Validate model invariants

Use after any change to the ODE system, its parameters or the solver settings,
and before quoting any result.

## Inputs

- The parameter set under test.
- Solver tolerances.

## Procedure

1. **Steady state**: with a zero glucose load, glucose must stay at `Gb`,
   insulin at `Ib` and remote insulin at zero, to solver tolerance. A drift here
   means the secretion threshold or a basal term is inconsistent.
2. **Positivity**: every state must remain non-negative over the whole horizon.
3. **Mass conservation**: `Qsto + Qgut` must be non-increasing, and the integral
   of the appearance rate must equal `f_abs x dose`.
4. **Analytic sub-check**: the stomach compartment must follow
   `Qsto(t) = dose x exp(-k_sto t)` exactly.
5. **Tolerance independence**: results at `rtol=1e-6` and `rtol=1e-11` must
   agree to the precision being reported.
6. **Monotone responses**: higher insulin action must lower the glucose area;
   slower gastric emptying must lower and delay the peak.
7. **Renal monotonicity**: projected eGFR must be non-increasing and floored.

## Commands

```bash
python -m pytest -q
python -m pytest -q tests/test_glucose_model.py
```

## Output contract

A checklist naming each invariant, the tolerance used and pass or fail. Any
failure must be reported with the parameter set that triggered it.

## Guardrails

- Never relax a tolerance or delete an assertion to get a green run; fix the
  model.
- A quantity that depends on the solver tolerance is not a result.
- Report the exact test command and its output.
