"""Shared pytest fixtures."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from metabolic_diabetic_biotwin import cohort, glucose_model  # noqa: E402


@pytest.fixture(scope="session")
def healthy():
    return glucose_model.phenotype("healthy")


@pytest.fixture(scope="session")
def ogtt(healthy):
    return glucose_model.simulate_ogtt(healthy)


@pytest.fixture(scope="session")
def small_cohort():
    return cohort.simulate_cohort(n=40)
