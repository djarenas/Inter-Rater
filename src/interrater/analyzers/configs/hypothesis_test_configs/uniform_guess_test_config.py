"""Configuration for the uniform guessing test."""

from __future__ import annotations

from dataclasses import dataclass
from typing import ClassVar

from .monte_carlo_test_config import MonteCarloTestConfig


@dataclass(frozen=True, kw_only=True)
class UniformGuessTestConfig(MonteCarloTestConfig):
    """I configure the test in which raters guess every category alike."""

    TESTER_METHOD: ClassVar[str] = "uniform_guess"

    # Attribute declarations
    # Inherited from parent class MonteCarloTestConfig
    coefficient_name: str
    alternative: str
    alpha: float
    n_resamples: int
    random_state: int
