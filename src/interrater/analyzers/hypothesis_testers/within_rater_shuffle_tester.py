"""The test that shuffles each rater's answers."""

from __future__ import annotations

from collections.abc import Iterator
from typing import ClassVar

import numpy as np

from ..configs.hypothesis_test_configs import WithinRaterShuffleTestConfig
from ..resampling_functions import within_rater_shuffle
from ...intermediates.results.hypothesis_test_results import (
    WithinRaterShuffleTestResult,
)
from .permutation_tester import PermutationTester


class WithinRaterShuffleTester(PermutationTester):
    """
    I shuffle each rater's answers across the subjects that rater rated.

    H₀: raters rate independently, each at their own rates. That makes the
    coefficients with per-rater chance (Cohen, Conger, Light) 0.

    Each column must be one rater. For slot columns (counts per subject, or
    different raters in the same column), use pool_and_redistribute.
    """

    TESTER_METHOD: ClassVar[str] = "within_rater_shuffle"
    CONFIG_CLASS: ClassVar[type] = WithinRaterShuffleTestConfig
    RESULT_CLASS: ClassVar[type] = WithinRaterShuffleTestResult
    ZERO_FOR: ClassVar[frozenset[str]] = frozenset({"per_rater"})
    _NULL_WORDS: ClassVar[str] = (
        "raters rate independently, each at their own rates"
    )

    def _draws(self) -> Iterator[np.ndarray]:
        return within_rater_shuffle(
            self._analyzer.estimator_input.category_index,
            n_resamples=self._config.n_resamples,
            random_state=self._config.random_state,
        )
