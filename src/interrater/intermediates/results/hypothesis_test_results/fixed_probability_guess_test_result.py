"""Result of the fixed-probability guessing test."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from types import MappingProxyType
from typing import ClassVar, Mapping

import numpy as np

from .monte_carlo_test_result import MonteCarloTestResult


@dataclass(frozen=True, kw_only=True)
class FixedProbabilityGuessTestResult(MonteCarloTestResult):
    """
    I am the result of the test in which raters guess with given
    probabilities.

    Attributes
    ----------
    probabilities : Mapping[str, float]
        Category name to probability; each above 0, summing to 1. Stored
        read-only.
    """

    TESTER_METHOD: ClassVar[str] = "fixed_probability_guess"

    # Attribute declarations
    # Inherited from parent class MonteCarloTestResult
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
    # Populated at this level
    probabilities: Mapping[str, float]

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate the inherited fields, then the probabilities."""
        super().__post_init__()
        prefix = self._error_prefix
        probabilities = self.probabilities
        if not isinstance(probabilities, Mapping) or not probabilities or any(
            isinstance(p, bool) or not isinstance(p, (int, float)) or p <= 0
            for p in probabilities.values()
        ):
            raise ValueError(
                f"{prefix}: probabilities must map each category to a "
                f"number above 0, got {probabilities!r}."
            )
        total = math.fsum(probabilities.values())
        if not math.isclose(total, 1.0, rel_tol=0.0, abs_tol=1e-9):
            raise ValueError(
                f"{prefix}: probabilities must sum to 1, got {total}."
            )
        object.__setattr__(
            self, "probabilities",
            MappingProxyType({k: float(v) for k, v in probabilities.items()}),
        )

    # Private helpers -------------------------------------------------------- #

    def _detail_lines(self) -> list[str]:
        shares = ", ".join(
            f"{category} {p:.2f}" for category, p in self.probabilities.items()
        )
        return super()._detail_lines() + [f"probabilities: {shares}"]

    def _summary_details(self) -> dict:
        details = super()._summary_details()
        details["probabilities"] = dict(self.probabilities)
        return details
