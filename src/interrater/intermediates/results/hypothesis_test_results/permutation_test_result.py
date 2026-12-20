"""Result of a permutation test."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .simulated_null_test_result import SimulatedNullTestResult


@dataclass(frozen=True, kw_only=True)
class PermutationTestResult(SimulatedNullTestResult):
    """I am the abstract base of the results that shuffle the answers."""

    # Attribute declarations
    # Inherited from parent class SimulatedNullTestResult
    null_hypothesis: str
    coefficient_name: str
    weights_type: str
    weight_matrix: list[list[float]] | None
    point_estimate: float
    alternative: str
    alpha: float
    p_value: float
    reject_null: bool
    # Re-declared with field(...), or == and repr would include the array
    null_distribution: np.ndarray = field(compare=False, repr=False)
    n_resamples: int
    n_usable: int
    n_at_or_above: int
    n_at_or_below: int
    random_state: int
