"""Base of the tests that take p from a normal z."""

from __future__ import annotations

from abc import abstractmethod
from typing import ClassVar

import numpy as np

from ...intermediates.results.analyzer_results.point_estimate_result import (
    CHANCE_MODELS,
)
from ...intermediates.results.hypothesis_test_results import (
    NormalTheoryTestResult,
)
from .hypothesis_tester import HypothesisTester


class NormalTheoryTester(HypothesisTester):
    """
    I am the abstract base of the z-tests.

    H₀ is coefficient = 0 for every coefficient, and the null is a normal
    with mean ``_null_mean()`` and SD ``_standard_error()``.
    """

    ZERO_FOR: ClassVar[frozenset[str]] = frozenset(CHANCE_MODELS)

    def _null_distribution(self):
        """The normal under H₀, as a frozen scipy.stats.norm."""
        from scipy import stats

        se = self._standard_error()
        if not (np.isfinite(se) and se > 0):
            raise ValueError(
                f"{self._error_prefix}: the standard error is {se}, so z is "
                f"undefined."
            )
        return stats.norm(loc=self._null_mean(), scale=se)

    def _null_mean(self) -> float:
        return 0.0

    @abstractmethod
    def _standard_error(self) -> float:
        """The SD of the null."""

    def _null_center(self, null) -> float:
        return float(null.mean())

    def _z(self, point: float, null) -> float:
        return (point - float(null.mean())) / float(null.std())

    def _p_value(self, point: float, null) -> float:
        return NormalTheoryTestResult.compute_p_value(
            self._z(point, null), self._config.alternative
        )

    def _normal_fields(self, point: float, null) -> dict:
        """The fields every z-test result has."""
        return {
            "z_statistic": self._z(point, null),
            "standard_error": float(null.std()),
            "null_mean": float(null.mean()),
        }
