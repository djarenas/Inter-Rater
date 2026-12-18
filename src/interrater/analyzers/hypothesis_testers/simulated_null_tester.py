"""Base of the tests that draw their null distribution."""

from __future__ import annotations

from abc import abstractmethod
from collections.abc import Iterator

import numpy as np

from ...intermediates.results.hypothesis_test_results import (
    SimulatedNullTestResult,
)
from .hypothesis_tester import HypothesisTester


class SimulatedNullTester(HypothesisTester):
    """
    I am the abstract base of the tests that draw their null: the
    coefficient on each of ``n_resamples`` drawn rating arrays.
    """

    @abstractmethod
    def _draws(self) -> Iterator[np.ndarray]:
        """Yield the drawn rating arrays."""

    def _null_distribution(self) -> np.ndarray:
        analyzer = self._analyzer
        return np.array([
            analyzer._estimate_from_input(analyzer._with_category_index(drawn))
            for drawn in self._draws()
        ], dtype=np.float64)

    def _null_center(self, null: np.ndarray) -> float:
        return float(np.nanmean(null))

    def _counts(self, point: float, null: np.ndarray) -> dict:
        """
        Usable draws, and those at or above and at or below the point.

        NaN draws are skipped and counted, as the bootstrap does. Values
        within 100 machine epsilons of the point (relative, but never less
        than 100 epsilons) count as ties, as in scipy.stats.permutation_test.
        """
        usable = null[~np.isnan(null)]
        if usable.size == 0:
            raise ValueError(
                f"{self._error_prefix}: every draw gave an undefined "
                f"coefficient (NaN), so there is no null distribution to "
                f"compare with."
            )
        tol = 100 * np.finfo(float).eps * max(abs(point), 1.0)
        return {
            "n_usable": int(usable.size),
            "n_at_or_above": int(np.sum(usable >= point - tol)),
            "n_at_or_below": int(np.sum(usable <= point + tol)),
        }

    def _p_value(self, point: float, null: np.ndarray) -> float:
        counts = self._counts(point, null)
        return SimulatedNullTestResult.compute_p_value(
            counts["n_at_or_above"], counts["n_at_or_below"],
            counts["n_usable"], self._config.alternative,
        )

    def _extra_result_fields(self) -> dict:
        """A leaf's own result fields. None by default."""
        return {}

    def _result(self, point, null, p_value, reject) -> SimulatedNullTestResult:
        return self.RESULT_CLASS(
            **self._shared_fields(point, null, p_value, reject),
            null_distribution=null,
            n_resamples=self._config.n_resamples,
            random_state=self._config.random_state,
            **self._counts(point, null),
            **self._extra_result_fields(),
        )
