# Systems pharmacology | Whose median is reported?

Compare the subgroup behind the reported median with the full virtual cohort.

[![Virtual subjects: 120 · Threshold crossings: 9](media/review.gif)](media/showcase.mp4)

**9 ÷ 120 × 100 = 7.5%** · Virtual subjects: 120 · Threshold crossings: 9

The 8.2-year median describes only the subgroup crossing the model threshold within ten years. It is not the median time for the full cohort or a patient prognosis.

[See the calculation](SHOWCASE.md) · [Source figures](examples/report-input.json) · [Result](examples/report-result.json) · [HD video](media/showcase.mp4) · [Still image](media/showcase-poster.png)

Run `python -m agents.report` locally or [check an answer from Claude or ChatGPT](SHOWCASE.md#check-a-claude-or-chatgpt-answer).
[Agents](AGENTS.md) · [Skill library](SKILLS.md) · [Report skill](skills/check-report/SKILL.md)

Synthetic project example or software check. The 3D artwork is illustrative. Research and education only.

## Original toolkit: metabolic-diabetic-biotwin
<!-- review-end -->

[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)
[![Status: research prototype](https://img.shields.io/badge/status-research%20prototype-orange.svg)](#disclaimer)
[![Tests: 60 passing](https://img.shields.io/badge/tests-60%20passing-brightgreen.svg)](tests)
[![Data: simulated](https://img.shields.io/badge/data-simulated-lightgrey.svg)](#disclaimer)

A mechanistic digital twin of glucose-insulin regulation, with an incretin
pharmacodynamic layer and a renal-function submodule, implemented on NumPy and
SciPy alone. Every subject and every measurement in this repository is
simulated by code in this repository.

## Problem statement

Type 2 diabetes programmes have to answer three quantitative questions long
before an outcome trial can answer them empirically, and all three are
structural rather than statistical.

- **What is actually impaired?** Two subjects with the same fasting glucose can
  differ completely in whether the defect is insulin sensitivity, beta-cell
  responsivity or gastric emptying. A single summary number cannot separate
  them; a model with separable parameters can, which is why the minimal model
  is still the workhorse for deriving an insulin sensitivity index from a
  tolerance test.
- **Where does a drug act, and does the dose buy anything?** An incretin effect
  is not one effect: it changes secretion, emptying and sensitivity by
  different amounts. Representing it as a modulation of named physiological
  parameters makes the dose-exposure-response chain explicit, including the
  point where the Emax term saturates and more dose stops helping.
- **Who progresses, and how fast?** Nephropathy is the complication that
  dominates long-term cost and outcome. Projecting eGFR and staging it against
  the standard cut-points turns a glycaemic simulation into something that can
  be reasoned about over a decade rather than over four hours.

This repository implements all three as transparent, unit-checked, invariant-
tested code, so that each assumption can be inspected and challenged rather
than inherited.

## Architecture

```mermaid
flowchart TD
    subgraph core["Mechanistic core"]
        A["TwinParameters<br/>SI = p3/p2, SG = p1"] --> B["glucose_model.simulate<br/>solve_ivp, LSODA"]
        B --> C["States: G, X, I, Qsto, Qgut<br/>Ra = f_abs x k_abs x Qgut"]
    end

    subgraph drug["Incretin layer"]
        D["DoseRegimen<br/>dose, interval, n doses"] --> E["simulate_pk<br/>1-compartment, first-order SC"]
        E --> F["Cavg, Cmax"]
        F --> G["E = C / (EC50 + C)"]
        G --> H["modulate()<br/>gamma up, k_sto down, p3 up"]
        H --> A
    end

    subgraph derived["Derived quantities"]
        C --> I["indices.describe<br/>AUC, G120, HOMA-IR"]
        C --> J["estimate_insulin_sensitivity<br/>least_squares identification"]
        C --> K["mean daily glucose"]
        K --> L["estimate_hba1c<br/>ADAG linear relation"]
    end

    subgraph kidney["Renal submodule"]
        L --> M["annual_slope<br/>HbA1c + SBP + UACR"]
        M --> N["project()<br/>eGFR trajectory"]
        N --> O["GFR G1-G5 / albuminuria A1-A3<br/>combined risk label"]
    end

    subgraph out["Reporting"]
        I --> P["report.build_report()"]
        J --> P
        O --> P
        P --> Q["CLI: biotwin-report / python main.py"]
    end

    R["cohort.generate_cohort<br/>seed 20260101"] --> A
    R --> M
```

## Quickstart

```bash
git clone <local path to this repository>
cd metabolic-diabetic-biotwin
pip install -e .

# full report
biotwin-report
# or, without installing
python main.py

# individual sections
biotwin-report ogtt
biotwin-report incretin
biotwin-report renal --subjects 200 --horizon-years 15 --out reports/renal.txt

# tests
python -m pytest -q
```

Only NumPy and SciPy are required. `pandas` and `matplotlib` are optional
extras (`pip install -e ".[tables,plots]"`) and no core code path imports them.

## Data schemas

### Model input: `TwinParameters`

| Field | Unit | Meaning |
| --- | --- | --- |
| `body_weight_kg`, `vg_dl_per_kg` | kg, dL/kg | Glucose distribution volume |
| `p1` | 1/min | Glucose effectiveness `SG` |
| `p2` | 1/min | Remote insulin action rate |
| `p3` | mL/(microU x min^2) | Insulin action gain |
| `n` | 1/min | Insulin fractional clearance |
| `gamma` | (microU/mL)/(mg/dL)/min | Static beta-cell responsivity |
| `kd` | (microU/mL)/(mg/dL) | Dynamic beta-cell responsivity |
| `glucose_basal`, `insulin_basal` | mg/dL, microU/mL | Fasting state |
| `k_sto`, `k_abs`, `f_abs` | 1/min, 1/min, fraction | Oral absorption chain |

### Simulation output: `Simulation`

| Field | Unit | Meaning |
| --- | --- | --- |
| `time_min` | min | Output grid |
| `glucose` | mg/dL | Plasma glucose |
| `remote_insulin` | 1/min | Insulin action in the remote compartment |
| `insulin` | microU/mL | Plasma insulin |
| `q_stomach`, `q_gut` | mg | Oral glucose compartments |
| `appearance` | mg/min | Rate of glucose appearance `Ra` |

### Derived output: `OgttIndices` and `SensitivityFit`

| Field | Unit | Meaning |
| --- | --- | --- |
| `peak_glucose`, `time_to_peak_min`, `glucose_120_min` | mg/dL, min | Excursion summary |
| `glucose_auc`, `insulin_auc` | mg/dL x min, microU/mL x min | Incremental areas |
| `homa_ir` | dimensionless | Fasting insulin-resistance index |
| `sg`, `p2`, `p3`, `si`, `rmse` | see above, mg/dL | Identified parameters and fit error |

### Drug output: `RegimenOutcome`

| Field | Unit | Meaning |
| --- | --- | --- |
| `c_avg_ng_ml`, `c_max_ng_ml` | ng/mL | Exposure over the final dosing interval |
| `effect_fraction` | 0 to 1 | `C / (EC50 + C)` |
| `peak_glucose`, `glucose_120_min`, `delta_glucose_120` | mg/dL | Response |
| `delta_auc_pct` | percent | Change in incremental glucose area |

### Renal output: `RenalTrajectory`

| Field | Unit | Meaning |
| --- | --- | --- |
| `years`, `egfr` | years, mL/min/1.73 m^2 | Projected trajectory |
| `slope_per_year` | mL/min/1.73 m^2 per year | Annual decline, negative |
| `gfr_stage`, `albuminuria_stage`, `risk_label` | category | G1-G5, A1-A3, low to very high |
| `years_to_g3a`, `years_to_g4` | years | First crossing of 60 and 30, or `inf` |

## Demo output

Captured verbatim from `python main.py` on Python 3.13.7, NumPy 2.5.4,
SciPy 1.18.1:

```text
==============================================================================
metabolic-diabetic-biotwin -- glucose-insulin digital twin report
generated 2026-12-23 16:52 UTC
DISCLAIMER: simulated physiology and simulated subjects, research and educational use only. Not validated for clinical, diagnostic or regulatory use, and not a source of medical advice.
==============================================================================

1. Oral glucose tolerance test (minimal-model twin)
---------------------------------------------------
phenotype          G0   peak G  t peak    G120     G AUC    I AUC  HOMA-IR  SI x1e4
healthy          92.0    158.2      33    83.9      2278     2001     2.04    9.000
prediabetes     104.0    196.6      46   122.6      6897     2110     3.34    3.000
type2           132.0    236.4      59   189.7     11657     1839     5.54    1.300
Minimal-model identification (prediabetes): SG=0.0240/min  p2=0.0201/min  SI=3.004 x1e-4 (mL/microU)/min  true SI=3.000  rmse=9.475e-03 mg/dL

2. Incretin (GLP-1 receptor agonist) dose-regimen comparison
------------------------------------------------------------
simulated subject: type 2 phenotype; PK half-life 80 h; weekly dosing, 8 administrations
regimen         dose mg     Cavg     Cmax   effect   peak G    G120   dG120   dAUC %
no treatment       0.00      0.0      0.0    0.000    236.4   189.7     0.0      0.0
low weekly         0.50     22.8     29.1    0.363    226.2   186.8    -2.9     -9.2
mid weekly         1.00     45.6     58.1    0.533    220.6   185.4    -4.3    -13.6
high weekly        2.00     91.2    116.3    0.695    214.5   184.0    -5.7    -17.9
Effect is a parameter modulation: beta-cell responsivity up, gastric emptying down, insulin action up.

3. Renal function projection (virtual cohort)
---------------------------------------------
subjects=120  horizon=10 years
phenotype         n   HbA1c %   UACR mg/g   eGFR0  eGFR end  slope/yr
healthy          52      4.95         6.7   103.7     102.1     -0.17
prediabetes      32      5.52        15.7    94.9      91.9     -0.20
type2            36      6.88        48.1    82.3      71.7     -1.11
GFR category at horizon: G1=59  G2=52  G3a=9  G3b=0  G4=0  G5=0
Combined risk label:     low=80  moderate=34  high=5  very high=1
Median slope treated=-0.13 vs untreated=-0.20 mL/min/1.73m2 per year
Flagged for nephropathy surveillance (high or very high): 6/120
Median time to eGFR<60 among those crossing it: 8.2 years (n=9)

DISCLAIMER: simulated physiology and simulated subjects, research and educational use only. Not validated for clinical, diagnostic or regulatory use, and not a source of medical advice.
```

The identification line is the sharpest behaviour check in the repository: the
minimal-model fit recovers `SI = 3.004e-4` from a curve generated with
`SI = 3.000e-4`, with a residual of 0.009 mg/dL.

Test run:

```text
............................................................             [100%]
60 passed in 49.84s
```

## Methods and citations

The implementations follow the standard published formulations of the models
named below. Each equation was written from its mathematical definition; no
text, figure or source code was copied from any publication, website or other
repository, and no method described by its authors as patented is implemented.

- **Glucose minimal model**, R. N. Bergman and colleagues, 1979 and 1981: the
  two-equation description of glucose disappearance with a remote insulin
  compartment, giving glucose effectiveness `SG = p1` and the insulin
  sensitivity index `SI = p3 / p2`.
- **Oral glucose absorption chain**: the stomach-to-gut-to-plasma cascade used
  in oral glucose models to replace an intravenous bolus with a physiological
  appearance rate, implemented here as two first-order compartments.
- **Proportional-derivative beta-cell secretion**: insulin secretion as a
  static term proportional to glucose above a threshold plus a dynamic term
  proportional to the rate of glucose rise, the standard decomposition of
  first- and second-phase secretion.
- **HOMA-IR**, D. R. Matthews and colleagues, 1985: `(G0 x I0) / 405` for
  glucose in mg/dL and insulin in microU/mL.
- **Minimal-model parameter identification**: least-squares estimation of
  `SG`, `p2` and `p3` with the measured insulin and appearance curves as known
  forcing inputs, solved with `scipy.optimize.least_squares`.
- **Emax pharmacodynamics**: fractional effect `E = C / (EC50 + C)`, the Hill
  equation with unit slope, applied as a modulation of physiological
  parameters.
- **One-compartment pharmacokinetics with first-order absorption**, with the
  steady-state relation `Cavg = F x Dose / (CL x tau)` used as an analytic
  check on the numerical simulation in `tests/test_incretin.py`.
- **A1c-Derived Average Glucose relation**, D. M. Nathan and colleagues, 2008:
  `HbA1c (%) = (mean glucose + 46.7) / 28.7` for glucose in mg/dL.
- **Chronic kidney disease staging**: the standard GFR categories G1 to G5 at
  90, 60, 45, 30 and 15 mL/min/1.73 m^2, and the albuminuria categories A1 to
  A3 at 30 and 300 mg/g, as used in routine kidney disease classification.

Two components are explicitly **not** published models and are labelled as the
author's own didactic constructions wherever they are used: the linear eGFR
slope model in `renal.annual_slope`, and the mean-daily-glucose proxy in
`cohort.mean_daily_glucose`. Phenotype parameter values are plausible
illustrative choices, not fitted to any dataset.

## Disclaimer

**Research and educational use only.** Every subject, measurement, dose and
trajectory in this repository is simulated by the code in this repository. No
real patient data, clinical trial data, pharmacovigilance or adverse-event
data, or proprietary dataset is included, derived from, or implied by anything
here. Subject identifiers carry a `SIM` prefix.

This software is **not validated for clinical, diagnostic or regulatory use**,
and it is **not medical advice**. It must not be used to inform the care of any
person, to interpret any real laboratory result, or to support a regulatory
submission. The simulated regimens do not represent any real product, brand or
approved dose. No organisation is claimed as a user of this software.

If you have a question about your own health, consult a qualified clinician.

## Author

**Naresh Vallakati** — Computational Pharmacologist.

MS in Pharmacology and Toxicology, Wright State University, Dayton, Ohio
(2025–present). B.Pharm, JNTU Hyderabad. Work focuses on quantitative systems
pharmacology: mechanistic ODE modelling of endocrine regulation,
pharmacokinetic-pharmacodynamic analysis, and long-horizon complication risk
modelling.

GitHub: [nareshbhargava98](https://github.com/nareshbhargava98) ·
Email: nareshbhargava98@gmail.com

## License

MIT — see [LICENSE](LICENSE). Copyright (c) 2026 Naresh Vallakati.


<!-- agent-showcase -->
## Synthetic agent showcase

See [SHOWCASE.md](SHOWCASE.md) for the source-linked report, animated walkthrough, and [SKILLS.md](SKILLS.md) index. The example is synthetic and not validated for clinical or regulatory use.
