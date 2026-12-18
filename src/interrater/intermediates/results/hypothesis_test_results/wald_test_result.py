"""Result of a Wald test."""

from __future__ import annotations

from dataclasses import dataclass

from .normal_theory_test_result import NormalTheoryTestResult


@dataclass(frozen=True, kw_only=True)
class WaldTestResult(NormalTheoryTestResult):
    """I am the abstract base of the z-tests with the SE at the estimate."""

    # Attribute declarations
    # Inherited from parent class NormalTheoryTestResult
    null_hypothesis: str
    coefficient_name: str
    weights_type: str
    weight_matrix: list[list[float]] | None
    point_estimate: float
    alternative: str
    alpha: float
    p_value: float
    reject_null: bool
    z_statistic: float
    standard_error: float
    null_mean: float
