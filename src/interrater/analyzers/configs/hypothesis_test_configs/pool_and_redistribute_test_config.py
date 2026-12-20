"""Configuration for the pool-and-redistribute test."""

from __future__ import annotations

from dataclasses import dataclass
from typing import ClassVar

from .permutation_test_config import PermutationTestConfig


@dataclass(frozen=True, kw_only=True)
class PoolAndRedistributeTestConfig(PermutationTestConfig):
    """I configure the test that pools all answers and deals them back."""

    TESTER_METHOD: ClassVar[str] = "pool_and_redistribute"

    # Attribute declarations
    # Inherited from parent class PermutationTestConfig
    coefficient_name: str
    alternative: str
    alpha: float
    n_resamples: int
    random_state: int
