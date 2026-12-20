"""The test in which raters guess uniformly."""

from __future__ import annotations

from collections.abc import Iterator
from typing import ClassVar

import numpy as np

from ..configs.hypothesis_test_configs import UniformGuessTestConfig
from ..resampling_functions import uniform_guess
from ...intermediates.results.analyzer_results.point_estimate_result import (
    CHANCE_MODELS,
)
from ...intermediates.results.hypothesis_test_results import (
    UniformGuessTestResult,
)
from .monte_carlo_tester import MonteCarloTester


class UniformGuessTester(MonteCarloTester):
    """
    I draw a uniformly random category in every rated cell.

    H₀: raters guess uniformly. Every coefficient is 0 under it, AC1 and
    Brennan-Prediger included.
    """

    TESTER_METHOD: ClassVar[str] = "uniform_guess"
    CONFIG_CLASS: ClassVar[type] = UniformGuessTestConfig
    RESULT_CLASS: ClassVar[type] = UniformGuessTestResult
    ZERO_FOR: ClassVar[frozenset[str]] = frozenset(CHANCE_MODELS)
    _NULL_WORDS: ClassVar[str] = "raters guess uniformly"

    def _draws(self) -> Iterator[np.ndarray]:
        data = self._analyzer.estimator_input
        return uniform_guess(
            data.category_index, data.n_categories,
            n_resamples=self._config.n_resamples,
            random_state=self._config.random_state,
        )
