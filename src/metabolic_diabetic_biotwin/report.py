"""Plain-text report assembly for the digital twin."""

from __future__ import annotations

from datetime import datetime, timezone

import numpy as np

from . import cohort as cohort_module
from . import glucose_model, incretin, indices, renal

DISCLAIMER = (
    "DISCLAIMER: simulated physiology and simulated subjects, research and "
    "educational use only. Not validated for clinical, diagnostic or "
    "regulatory use, and not a source of medical advice."
)


def _rule(title: str) -> str:
    return f"\n{title}\n{'-' * len(title)}"


def ogtt_section() -> str:
    """Render the oral glucose tolerance test across the three phenotypes."""
    lines = [_rule("1. Oral glucose tolerance test (minimal-model twin)")]
    lines.append(
        f"{'phenotype':<14}{'G0':>7}{'peak G':>9}{'t peak':>8}{'G120':>8}"
        f"{'G AUC':>10}{'I AUC':>9}{'HOMA-IR':>9}{'SI x1e4':>9}"
    )
    for name in ("healthy", "prediabetes", "type2"):
        params = glucose_model.phenotype(name)
        sim = glucose_model.simulate_ogtt(params)
        idx = indices.describe(sim)
        lines.append(
            f"{name:<14}{idx.fasting_glucose:>7.1f}{idx.peak_glucose:>9.1f}"
            f"{idx.time_to_peak_min:>8.0f}{idx.glucose_120_min:>8.1f}"
            f"{idx.glucose_auc:>10.0f}{idx.insulin_auc:>9.0f}"
            f"{idx.homa_ir:>9.2f}{params.insulin_sensitivity * 1e4:>9.3f}"
        )

    params = glucose_model.phenotype("prediabetes")
    sim = glucose_model.simulate_ogtt(params)
    fit = indices.estimate_insulin_sensitivity(
        sim.time_min, sim.glucose, sim.insulin, sim.appearance, params
    )
    lines.append(
        f"Minimal-model identification (prediabetes): SG={fit.sg:.4f}/min  "
        f"p2={fit.p2:.4f}/min  SI={fit.si * 1e4:.3f} x1e-4 (mL/microU)/min  "
        f"true SI={params.insulin_sensitivity * 1e4:.3f}  rmse={fit.rmse:.3e} mg/dL"
    )
    return "\n".join(lines)


def incretin_section() -> str:
    """Render the GLP-1 receptor agonist dose-regimen comparison."""
    params = glucose_model.phenotype("type2")
    outcomes = incretin.compare_regimens(params)
    pk = incretin.IncretinPK()
    lines = [_rule("2. Incretin (GLP-1 receptor agonist) dose-regimen comparison")]
    lines.append(
        f"simulated subject: type 2 phenotype; PK half-life {pk.half_life_h:.0f} h; "
        f"weekly dosing, 8 administrations"
    )
    lines.append(
        f"{'regimen':<14}{'dose mg':>9}{'Cavg':>9}{'Cmax':>9}{'effect':>9}"
        f"{'peak G':>9}{'G120':>8}{'dG120':>8}{'dAUC %':>9}"
    )
    for o in outcomes:
        lines.append(
            f"{o.regimen.label:<14}{o.regimen.dose_mg:>9.2f}{o.c_avg_ng_ml:>9.1f}"
            f"{o.c_max_ng_ml:>9.1f}{o.effect_fraction:>9.3f}{o.peak_glucose:>9.1f}"
            f"{o.glucose_120_min:>8.1f}{o.delta_glucose_120:>8.1f}{o.delta_auc_pct:>9.1f}"
        )
    lines.append(
        "Effect is a parameter modulation: beta-cell responsivity up, gastric "
        "emptying down, insulin action up."
    )
    return "\n".join(lines)


def renal_section(n: int = 120, horizon_years: float = 10.0) -> str:
    """Render the renal projection for the virtual cohort."""
    outcomes = cohort_module.simulate_cohort(n=n, horizon_years=horizon_years)
    trajectories = [o.trajectory for o in outcomes]
    lines = [_rule("3. Renal function projection (virtual cohort)")]
    lines.append(f"subjects={len(outcomes)}  horizon={horizon_years:.0f} years")

    lines.append(f"{'phenotype':<14}{'n':>5}{'HbA1c %':>10}{'UACR mg/g':>12}"
                 f"{'eGFR0':>8}{'eGFR end':>10}{'slope/yr':>10}")
    for name in ("healthy", "prediabetes", "type2"):
        group = [o for o in outcomes if o.subject.phenotype == name]
        if not group:
            continue
        lines.append(
            f"{name:<14}{len(group):>5d}"
            f"{np.median([o.hba1c_pct for o in group]):>10.2f}"
            f"{np.median([o.subject.uacr_mg_g for o in group]):>12.1f}"
            f"{np.median([o.subject.baseline_egfr for o in group]):>8.1f}"
            f"{np.median([o.trajectory.egfr[-1] for o in group]):>10.1f}"
            f"{np.median([o.trajectory.slope_per_year for o in group]):>10.2f}"
        )

    stages = renal.stage_distribution(trajectories)
    risks = renal.risk_distribution(trajectories)
    lines.append("GFR category at horizon: " + "  ".join(f"{k}={v}" for k, v in stages.items()))
    lines.append("Combined risk label:     " + "  ".join(f"{k}={v}" for k, v in risks.items()))

    treated = [t for t, o in zip(trajectories, outcomes) if o.subject.treated]
    untreated = [t for t, o in zip(trajectories, outcomes) if not o.subject.treated]
    if treated and untreated:
        lines.append(
            f"Median slope treated={np.median([t.slope_per_year for t in treated]):.2f} vs "
            f"untreated={np.median([t.slope_per_year for t in untreated]):.2f} "
            "mL/min/1.73m2 per year"
        )
    flagged = [t for t in trajectories if t.risk_label in ("high", "very high")]
    lines.append(
        f"Flagged for nephropathy surveillance (high or very high): "
        f"{len(flagged)}/{len(trajectories)}"
    )
    reaching = [t.years_to_g3a for t in trajectories if np.isfinite(t.years_to_g3a)]
    if reaching:
        lines.append(
            f"Median time to eGFR<60 among those crossing it: "
            f"{np.median(reaching):.1f} years (n={len(reaching)})"
        )
    return "\n".join(lines)


def build_report(n: int = 120, horizon_years: float = 10.0) -> str:
    """Assemble the full text report."""
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    header = [
        "=" * 78,
        "metabolic-diabetic-biotwin -- glucose-insulin digital twin report",
        f"generated {stamp}",
        DISCLAIMER,
        "=" * 78,
    ]
    body = [ogtt_section(), incretin_section(), renal_section(n, horizon_years)]
    return "\n".join(header) + "\n" + "\n".join(body) + "\n\n" + DISCLAIMER + "\n"
