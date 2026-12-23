---
name: simulate-ogtt
description: Simulate an oral glucose tolerance test with the minimal-model twin and report glucose, insulin and derived indices with their units.
---

# Simulate an oral glucose tolerance test

Use when asked how a simulated phenotype handles an oral glucose load.

## Inputs

- Phenotype: `healthy`, `prediabetes` or `type2`, or an explicit
  `TwinParameters` instance.
- Glucose load in grams (75 g is the standard test).
- Horizon in minutes (240 is usual) and output resolution.

## Procedure

1. Choose parameters with `glucose_model.phenotype(name)` or build them
   explicitly; record `SI = p3/p2` and `SG = p1` before simulating.
2. Run `glucose_model.simulate_ogtt(params, grams=75)`.
3. Check the invariants before reading any number:
   - all five states non-negative;
   - `Qsto + Qgut` non-increasing and tending to zero;
   - the integral of `Ra` equal to `f_abs x dose`;
   - glucose starting exactly at `Gb`.
4. Summarise with `indices.describe(simulation)`.
5. Report peak glucose and its time, the 120-minute value, the incremental
   areas, and HOMA-IR.

## Commands

```bash
biotwin-report ogtt
```

## Output contract

A single table row per phenotype with units in the header, followed by one
sentence naming which parameter difference drives the difference in outcome.

## Guardrails

- Never compare a simulated 120-minute glucose to a diagnostic threshold for a
  real person; the thresholds exist, the subject does not.
- Always state units: mg/dL, microU/mL, minutes.
- Refuse any request to interpret a real glucose result.
