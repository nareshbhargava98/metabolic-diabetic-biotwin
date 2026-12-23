---
name: compare-incretin-regimens
description: Compare simulated GLP-1 receptor agonist dose regimens by steady-state exposure and post-challenge glucose, using parameter modulation of the base twin.
---

# Compare incretin dose regimens

Use when asked how a simulated dose or interval changes glucose tolerance.

## Inputs

- Base phenotype parameters.
- A list of regimens: dose in mg, interval in hours, number of administrations.
- Pharmacokinetic parameters (`ka`, `ke`, `Vd`, bioavailability).
- Pharmacodynamic parameters (`EC50` and the three `Emax` terms).

## Procedure

1. Simulate the repeated-dose pharmacokinetics and take the average and maximum
   concentration over the **final** interval, not the first; early intervals are
   not at steady state.
2. Sanity-check the average against the analytic steady-state relation
   `Cavg = F x Dose / (CL x tau)` with `CL = ke x Vd`.
3. Convert exposure to the fractional effect `E = C / (EC50 + C)`.
4. Apply the modulation: beta-cell responsivity up, gastric emptying down,
   insulin action up.
5. Re-run the oral challenge per regimen and report peak glucose, the
   120-minute value and the change in incremental area versus the zero-dose
   reference.
6. Confirm the dose response is monotone; a non-monotone result means a
   parameter or unit error, not a discovery.

## Commands

```bash
biotwin-report incretin
```

## Output contract

One row per regimen: dose, `Cavg`, `Cmax`, effect fraction, peak glucose,
120-minute glucose, change in 120-minute glucose, percent change in area. State
explicitly which parameters the effect modulates.

## Guardrails

- The doses and parameters are invented. Never map a simulated regimen onto a
  real product, brand or approved dose.
- Report the saturation of the Emax term: once `E` exceeds roughly 0.8, more
  dose buys very little effect and this must be stated.
- Refuse any request to recommend a dose for a person.
