"""The test that pools all answers and deals them back."""

from __future__ import annotations

from collections.abc import Iterator
from typing import ClassVar

import numpy as np

from ..configs.hypothesis_test_configs import PoolAndRedistributeTestConfig
from ..resampling_functions import pool_and_redistribute
from ...intermediates.results.hypothesis_test_results import (
    PoolAndRedistributeTestResult,
)
from .permutation_tester import PermutationTester


class PoolAndRedistributeTester(PermutationTester):
    """
    I pool all answers and deal them back into the rated cells.

    H₀: raters rate independently, at shared rates. That makes the
    coefficients with pooled chance (Fleiss, Scott) and Krippendorff's
    alpha 0.
    """

    TESTER_METHOD: ClassVar[str] = "pool_and_redistribute"
    CONFIG_CLASS: ClassVar[type] = PoolAndRedistributeTestConfig
    RESULT_CLASS: ClassVar[type] = PoolAndRedistributeTestResult
    ZERO_FOR: ClassVar[frozenset[str]] = frozenset({"pooled", "krippendorff"})
    _NULL_WORDS: ClassVar[str] = "raters rate independently, at shared rates"

    def _draws(self) -> Iterator[np.ndarray]:
        return pool_and_redistribute(
            self._analyzer.estimator_input.category_index,
            n_resamples=self._config.n_resamples,
            random_state=self._config.random_state,
        )
