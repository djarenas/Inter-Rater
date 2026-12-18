"""Result of the pool-and-redistribute test."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import ClassVar

import numpy as np

from .permutation_test_result import PermutationTestResult


@dataclass(frozen=True, kw_only=True)
class PoolAndRedistributeTestResult(PermutationTestResult):
    """I am the result of the test that pools and deals back the answers."""

    TESTER_METHOD: ClassVar[str] = "pool_and_redistribute"

    # Attribute declarations
    # Inherited from parent class PermutationTestResult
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
