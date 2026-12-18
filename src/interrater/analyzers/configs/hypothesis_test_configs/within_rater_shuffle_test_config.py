"""Configuration for the within-rater shuffle test."""

from __future__ import annotations

from dataclasses import dataclass
from typing import ClassVar

from .permutation_test_config import PermutationTestConfig


@dataclass(frozen=True, kw_only=True)
class WithinRaterShuffleTestConfig(PermutationTestConfig):
    """I configure the test that shuffles each rater's answers."""

    TESTER_METHOD: ClassVar[str] = "within_rater_shuffle"

    # Attribute declarations
    # Inherited from parent class PermutationTestConfig
    coefficient_name: str
    alternative: str
    alpha: float
    n_resamples: int
    random_state: int
