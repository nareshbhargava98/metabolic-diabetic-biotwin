# Skill index

The existing [AGENTS.md](AGENTS.md) defines the operating contract. These
playbooks are documentation for a human or compatible assistant; their
presence does not mean an autonomous runtime is running.

- [Compare Incretin Regimens](skills/compare-incretin-regimens.md)
- [Evidence Handoff Review](skills/evidence-handoff-review.md)
- [Identify Insulin Sensitivity](skills/identify-insulin-sensitivity.md)
- [Project Renal Risk](skills/project-renal-risk.md)
- [Simulate Ogtt](skills/simulate-ogtt.md)
- [Validate Model Invariants](skills/validate-model-invariants.md)

The evidence-handoff example is a deterministic, offline metadata check.
Bundled examples are synthetic and not validated for clinical or regulatory use.

<!-- review-case -->
## Systems pharmacology example

[What did the simulation assume?](skills/review-simulation-assumptions/SKILL.md) · [Metadata exercise](examples/evidence_case.json) · [Expected JSON](examples/expected-handoff.json)

Ask for the assumptions recorded with this run. Do not infer them from the shape of a curve.

<!-- report-review -->
## Report review

[Whose median is reported?](SHOWCASE.md) · [Skill](skills/check-report/SKILL.md) · [Offline reviewer](agents/report.py)

It is not the median time for the full cohort or a patient prognosis.
