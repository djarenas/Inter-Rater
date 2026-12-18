"""The test in which raters guess with given probabilities."""

from __future__ import annotations

from collections.abc import Iterator
from typing import ClassVar

import numpy as np

from ..configs.hypothesis_test_configs import (
    FixedProbabilityGuessTestConfig,
)
from ..resampling_functions import fixed_probability_guess
from ...intermediates.results.hypothesis_test_results import (
    FixedProbabilityGuessTestResult,
)
from .monte_carlo_tester import MonteCarloTester


class FixedProbabilityGuessTester(MonteCarloTester):
    """
    I draw a category with the given probabilities in every rated cell.

    H₀: raters guess independently with those probabilities. Every
    coefficient is 0 under it except Gwet's AC1 and Brennan-Prediger, whose
    chance terms assume uniform guessing.
    """

    TESTER_METHOD: ClassVar[str] = "fixed_probability_guess"
    CONFIG_CLASS: ClassVar[type] = FixedProbabilityGuessTestConfig
    RESULT_CLASS: ClassVar[type] = FixedProbabilityGuessTestResult
    ZERO_FOR: ClassVar[frozenset[str]] = frozenset(
        {"per_rater", "pooled", "krippendorff"}
    )
    _NULL_WORDS: ClassVar[str] = "raters guess with the given probabilities"

    def _check_data(self) -> None:
        """The probabilities must name exactly the semantics' categories."""
        names = self._analyzer.ratings.semantics.categories.names
        given = set(self._config.probabilities)
        missing = [name for name in names if name not in given]
        unknown = sorted(given - set(names))
        if missing or unknown:
            raise ValueError(
                f"{self._error_prefix}: probabilities must name exactly the "
                f"categories {list(names)}; missing {missing}, unknown "
                f"{unknown}."
            )

    def _draws(self) -> Iterator[np.ndarray]:
        names = self._analyzer.ratings.semantics.categories.names
        return fixed_probability_guess(
            self._analyzer.estimator_input.category_index,
            np.array([self._config.probabilities[name] for name in names]),
            n_resamples=self._config.n_resamples,
            random_state=self._config.random_state,
        )

    def _extra_result_fields(self) -> dict:
        return {"probabilities": dict(self._config.probabilities)}
