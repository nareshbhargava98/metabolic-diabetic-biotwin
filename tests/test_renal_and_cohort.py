"""Checks for renal staging, decline projection, the cohort and the CLI."""

from __future__ import annotations

import numpy as np
import pytest

from metabolic_diabetic_biotwin import cli, cohort, renal, report


@pytest.mark.parametrize(
    "egfr, expected",
    [(120, "G1"), (90, "G1"), (89.9, "G2"), (60, "G2"), (59.9, "G3a"),
     (45, "G3a"), (44.9, "G3b"), (30, "G3b"), (29.9, "G4"), (15, "G4"), (14.9, "G5")],
)
def test_gfr_category_boundaries(egfr, expected):
    assert renal.gfr_stage(egfr) == expected


@pytest.mark.parametrize(
    "uacr, expected",
    [(5, "A1"), (29.9, "A1"), (30, "A2"), (299.9, "A2"), (300, "A3"), (2500, "A3")],
)
def test_albuminuria_category_boundaries(uacr, expected):
    assert renal.albuminuria_stage(uacr) == expected


def test_combined_risk_labels():
    assert renal.risk_label(110.0, 8.0) == "low"
    assert renal.risk_label(110.0, 120.0) == "moderate"
    assert renal.risk_label(50.0, 8.0) == "moderate"
    assert renal.risk_label(50.0, 400.0) == "very high"
    assert renal.risk_label(20.0, 5.0) == "very high"


def test_estimated_hba1c_matches_the_published_linear_relation():
    assert renal.estimate_hba1c(154.6) == pytest.approx(7.0, abs=0.02)
    assert renal.estimate_hba1c(125.5) == pytest.approx(6.0, abs=0.02)
    assert renal.estimate_hba1c(200.0) > renal.estimate_hba1c(100.0)


def test_slope_responds_to_each_risk_factor():
    base = renal.RenalRiskFactors(baseline_egfr=95.0, hba1c_pct=7.0,
                                  systolic_bp_mmhg=130.0, uacr_mg_g=10.0)
    reference = renal.annual_slope(base)
    assert reference == pytest.approx(-0.90, abs=1e-9)
    worse_glucose = renal.annual_slope(
        renal.RenalRiskFactors(95.0, 10.0, 130.0, 10.0)
    )
    worse_bp = renal.annual_slope(renal.RenalRiskFactors(95.0, 7.0, 170.0, 10.0))
    worse_acr = renal.annual_slope(renal.RenalRiskFactors(95.0, 7.0, 130.0, 600.0))
    assert worse_glucose < reference
    assert worse_bp < reference
    assert worse_acr < reference
    treated = renal.annual_slope(renal.RenalRiskFactors(95.0, 10.0, 170.0, 600.0, treated=True))
    untreated = renal.annual_slope(renal.RenalRiskFactors(95.0, 10.0, 170.0, 600.0))
    assert treated > untreated
    assert treated == pytest.approx(0.65 * untreated)


def test_slope_is_always_a_decline():
    best = renal.annual_slope(renal.RenalRiskFactors(120.0, 4.5, 95.0, 2.0, treated=True))
    assert best < 0.0
    assert best >= -1.0


def test_trajectory_is_monotone_floored_and_staged():
    factors = renal.RenalRiskFactors(baseline_egfr=78.0, hba1c_pct=9.5,
                                     systolic_bp_mmhg=155.0, uacr_mg_g=450.0)
    traj = renal.project(factors, horizon_years=20.0)
    assert traj.egfr[0] == pytest.approx(78.0)
    assert np.all(np.diff(traj.egfr) <= 1e-12)
    assert np.all(traj.egfr >= 4.0)
    assert traj.albuminuria_stage == "A3"
    assert traj.gfr_stage == renal.gfr_stage(float(traj.egfr[-1]))
    assert traj.risk_label in renal.RISK_ORDER
    assert 0.0 < traj.years_to_g3a < traj.years_to_g4 < 20.0
    crossing = float(np.interp(traj.years_to_g3a, traj.years, traj.egfr))
    assert crossing == pytest.approx(60.0, abs=0.5)


def test_trajectory_without_a_crossing_reports_infinity():
    traj = renal.project(
        renal.RenalRiskFactors(135.0, 5.0, 110.0, 4.0, treated=True), horizon_years=5.0
    )
    assert traj.years_to_g3a == float("inf")
    assert traj.years_to_g4 == float("inf")
    assert traj.gfr_stage == "G1"


def test_project_rejects_invalid_baseline():
    with pytest.raises(ValueError):
        renal.project(renal.RenalRiskFactors(0.0, 7.0, 130.0, 10.0))


def test_cohort_is_deterministic_and_seed_dependent():
    a = cohort.generate_cohort(n=25, seed=7)
    b = cohort.generate_cohort(n=25, seed=7)
    c = cohort.generate_cohort(n=25, seed=8)
    assert [s.subject_id for s in a] == [s.subject_id for s in b]
    assert [s.params.p3 for s in a] == [s.params.p3 for s in b]
    assert [s.params.p3 for s in a] != [s.params.p3 for s in c]


def test_cohort_draws_are_physiologically_admissible():
    subjects = cohort.generate_cohort(n=200, seed=99)
    assert all(s.subject_id.startswith("SIMSUB") for s in subjects)
    assert all(s.params.p3 > 0 and s.params.p1 > 0 and s.params.p2 > 0 for s in subjects)
    assert all(2.0 <= s.uacr_mg_g <= 2500.0 for s in subjects)
    assert all(25.0 <= s.baseline_egfr <= 140.0 for s in subjects)
    assert all(95.0 <= s.systolic_bp_mmhg <= 185.0 for s in subjects)
    assert {s.phenotype for s in subjects} == {"healthy", "prediabetes", "type2"}


def test_mean_daily_glucose_is_between_fasting_and_mean(ogtt):
    value = cohort.mean_daily_glucose(ogtt.time_min, ogtt.glucose)
    assert ogtt.glucose[0] <= value <= float(np.mean(ogtt.glucose))


def test_cohort_outcomes_link_glycaemia_to_renal_decline(small_cohort):
    assert len(small_cohort) == 40
    by_phenotype: dict[str, list[float]] = {}
    for outcome in small_cohort:
        assert outcome.hba1c_pct > 3.0
        assert outcome.trajectory.slope_per_year < 0.0
        assert outcome.trajectory.egfr[-1] <= outcome.subject.baseline_egfr
        by_phenotype.setdefault(outcome.subject.phenotype, []).append(outcome.hba1c_pct)
    assert np.median(by_phenotype["type2"]) > np.median(by_phenotype["healthy"])
    slopes_t2 = [o.trajectory.slope_per_year for o in small_cohort
                 if o.subject.phenotype == "type2"]
    slopes_h = [o.trajectory.slope_per_year for o in small_cohort
                if o.subject.phenotype == "healthy"]
    assert np.median(slopes_t2) < np.median(slopes_h)


def test_distributions_count_every_subject(small_cohort):
    trajectories = [o.trajectory for o in small_cohort]
    assert sum(renal.stage_distribution(trajectories).values()) == len(trajectories)
    assert sum(renal.risk_distribution(trajectories).values()) == len(trajectories)


def test_report_contains_every_section_and_the_disclaimer():
    text = report.build_report(n=20, horizon_years=8.0)
    assert "Oral glucose tolerance test" in text
    assert "Incretin" in text
    assert "Renal function projection" in text
    assert "Minimal-model identification" in text
    assert report.DISCLAIMER in text


@pytest.mark.parametrize("section", ["ogtt", "incretin", "renal"])
def test_cli_sections_run(section, capsys):
    assert cli.main([section, "--subjects", "15"]) == 0
    assert len(capsys.readouterr().out.splitlines()) > 3


def test_cli_writes_a_report_file(tmp_path, capsys):
    target = tmp_path / "nested" / "twin.txt"
    assert cli.main(["renal", "--subjects", "12", "--out", str(target)]) == 0
    capsys.readouterr()
    assert "GFR category at horizon" in target.read_text(encoding="utf-8")


def test_cli_rejects_bad_arguments():
    with pytest.raises(SystemExit):
        cli.main(["ogtt", "--subjects", "0"])
    with pytest.raises(SystemExit):
        cli.main(["not-a-section"])
