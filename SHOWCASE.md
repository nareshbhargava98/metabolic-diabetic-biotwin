# Systems pharmacology: Whose median is reported?

Compare the subgroup behind the reported median with the full virtual cohort.

**Source:** README.md · Demo output in `metabolic-diabetic-biotwin`. The download includes the aggregate snapshot,
not the underlying dataset. These are synthetic project examples or software checks.

| Measure | Value |
| --- | ---: |
| Virtual subjects | 120 |
| Threshold crossings | 9 |

**Calculation:** 9 ÷ 120 × 100 = 7.5%

The 8.2-year median describes only the subgroup crossing the model threshold within ten years. **Limit:** It is not the median time for the full cohort or a patient prognosis.

## Reproduce the calculation

From the extracted folder or repository root, use Python 3.11 or later. No dependencies or API keys are needed.

```console
python -m agents.report
python -m agents.report prompt
```

The first command calculates the [result](examples/report-result.json) from the
[source snapshot](examples/report-input.json). It does not rerun the underlying study.
The second prints the [model prompt](examples/report-prompt.txt) locally.

## Check a Claude or ChatGPT answer

Optionally paste only the supplied prompt into a new chat. Save the JSON reply without
Markdown fences as `reply.json`. Use `Get-Content -Raw reply.json | python -m agents.report check`
in PowerShell or `python -m agents.report check < reply.json` in a POSIX shell.
Try removing a source in a copy: the checker should reject it. No data is sent automatically.
Agreement checks arithmetic and provenance, not scientific validity.

[Review skill](skills/check-report/SKILL.md) · Research and education only. Human review required.
