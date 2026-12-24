---
name: check-report
description: Reconcile the aggregate figures in the systems pharmacology example and verify a proposed JSON summary.
---

# Whose median is reported?

1. Use `examples/report-input.json` only. The figures are a snapshot from README.md · Demo output.
2. Compare the subgroup behind the reported median with the full virtual cohort. Keep the units and source references together.
3. Run `python -m agents.report` and compare with `examples/report-result.json`.
4. To evaluate a model answer, pass its raw JSON to `python -m agents.report check` on standard input.
   Reject mismatched values, missing sources and changed review status.
5. Explain this limit: It is not the median time for the full cohort or a patient prognosis. Leave approval to a human.
