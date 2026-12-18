"""Configuration for the fixed-probability guessing test."""

from __future__ import annotations

import math
from dataclasses import dataclass
from types import MappingProxyType
from typing import ClassVar, Mapping

from .monte_carlo_test_config import MonteCarloTestConfig


@dataclass(frozen=True, kw_only=True)
class FixedProbabilityGuessTestConfig(MonteCarloTestConfig):
    """
    I configure the test in which raters guess with given probabilities.

    The tester checks that the probabilities name exactly the categories
    of the ratings.

    Attributes
    ----------
    probabilities : Mapping[str, float]
        Required. Category name to probability; each above 0, summing to
        1. Stored read-only.
    """

    TESTER_METHOD: ClassVar[str] = "fixed_probability_guess"

    # Attribute declarations
    # Inherited from parent class MonteCarloTestConfig
    coefficient_name: str
    alternative: str
    alpha: float
    n_resamples: int
    random_state: int
    # Populated at this level
    probabilities: Mapping[str, float] | None = None

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate the inherited fields, then the probabilities."""
        super().__post_init__()
        probabilities = self.probabilities
        if probabilities is None:
            raise ValueError(
                f"{self._error_prefix}: tester_method: "
                f"{self.TESTER_METHOD} needs probabilities, a mapping of "
                f"each category to its probability."
            )
        if not isinstance(probabilities, Mapping) or not probabilities:
            raise TypeError(
                f"{self._error_prefix}: probabilities must be a non-empty "
                f"mapping of category to probability, "
                f"got {probabilities!r}."
            )
        for category, p in probabilities.items():
            if not isinstance(category, str):
                raise TypeError(
                    f"{self._error_prefix}: probabilities keys must be "
                    f"category names (strings), got {category!r}."
                )
            # bool is a subclass of int, so True would pass as 1
            if isinstance(p, bool) or not isinstance(p, (int, float)):
                raise TypeError(
                    f"{self._error_prefix}: the probability of "
                    f"{category!r} must be a number, got {p!r}."
                )
            if not p > 0:
                raise ValueError(
                    f"{self._error_prefix}: the probability of "
                    f"{category!r} must be above 0, got {p}."
                )
        total = math.fsum(probabilities.values())
        if not math.isclose(total, 1.0, rel_tol=0.0, abs_tol=1e-9):
            raise ValueError(
                f"{self._error_prefix}: probabilities must sum to 1, "
                f"got {total}."
            )
        object.__setattr__(
            self, "probabilities",
            MappingProxyType({k: float(v) for k, v in probabilities.items()}),
        )

    # Public API ------------------------------------------------------------- #

    def summary(self) -> dict:
        """My settings as a plain dict, with tester_method first."""
        result = super().summary()
        result["probabilities"] = dict(self.probabilities)
        return result
