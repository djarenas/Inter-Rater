"""Configuration for the permutation tests."""

from __future__ import annotations

from dataclasses import dataclass

from .simulated_null_test_config import SimulatedNullTestConfig


@dataclass(frozen=True, kw_only=True)
class PermutationTestConfig(SimulatedNullTestConfig):
    """I am the abstract base of the configs that shuffle the answers."""

    # Attribute declarations
    # Inherited from parent class SimulatedNullTestConfig
    coefficient_name: str
    alternative: str
    alpha: float
    n_resamples: int
    random_state: int
