---
name: project-renal-risk
description: Project eGFR trajectories for a virtual cohort and assign GFR, albuminuria and combined risk categories using the standard published cut-points.
---

# Project renal risk

Use when asked how kidney function evolves for simulated subjects.

## Inputs

- Baseline eGFR in mL/min/1.73 m^2.
- HbA1c in percent, derived from simulated mean glucose where possible.
- Systolic blood pressure in mmHg.
- Urine albumin-to-creatinine ratio in mg/g.
- Treated flag and projection horizon in years.

## Procedure

1. Derive HbA1c from the simulated mean glucose so the renal projection is a
   consequence of the mechanistic model, not an independent draw.
2. Compute the annual slope and state each contributing term separately.
3. Project the trajectory and check it is monotone non-increasing and floored.
4. Assign the GFR category at the standard cut-points 90, 60, 45, 30 and 15,
   and the albuminuria category at 30 and 300 mg/g.
5. Combine the two categories into the risk label and count how many subjects
   fall into `high` or `very high`.
6. Report the time to cross eGFR 60 and eGFR 30 where the crossing occurs
   inside the horizon; report `inf` otherwise rather than extrapolating.

## Commands

```bash
biotwin-report renal --subjects 120 --horizon-years 10
```

## Output contract

A per-phenotype summary (median HbA1c, UACR, baseline and final eGFR, slope),
the category counts, the treated versus untreated slope comparison, and the
number flagged for surveillance.

## Guardrails

- The cut-points are standard and published; the **slope model is a didactic
  construction by the author** and must be described that way every time.
- A linear slope cannot represent acute kidney injury or recovery; say so.
- Never flag a real person, and never interpret a real eGFR value.
