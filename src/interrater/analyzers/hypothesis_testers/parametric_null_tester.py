"""The z-test with a published null variance."""

from __future__ import annotations

from functools import cached_property
from typing import ClassVar

import numpy as np

from ..coefficient_support import WEIGHTED_PARAMETRIC_NULL_COEFFICIENTS
from ..configs.hypothesis_test_configs import ParametricNullTestConfig
from ..variance_functions import NullVariance, parametric_null_problem
from ...intermediates.results.hypothesis_test_results import (
    ParametricNullTestResult,
)
from .normal_theory_tester import NormalTheoryTester


class ParametricNullTester(NormalTheoryTester):
    """
    I test with the analyzer's published null variance
    (``_null_variance()``): Fleiss, Scott and Cohen.

    For Fleiss and Scott the null mean is Fleiss, Nee & Landis's bias term,
    -1/(N(n-1)), which overstates the bias for small N. With that and the
    normal approximation, the test rejects more often than alpha at small N.
    """

    TESTER_METHOD: ClassVar[str] = "parametric_null"
    CONFIG_CLASS: ClassVar[type] = ParametricNullTestConfig
    RESULT_CLASS: ClassVar[type] = ParametricNullTestResult

    def _check_data(self) -> None:
        """Balanced data; weights only if the variance has a weighted form."""
        analyzer = self._analyzer
        problem = parametric_null_problem(
            analyzer.balance_profile,
            weighted=getattr(analyzer, "weights", None) is not None,
            allow_weights=(
                self._config.coefficient_name
                in WEIGHTED_PARAMETRIC_NULL_COEFFICIENTS
            ),
        )
        if problem is not None:
            raise ValueError(
                f"{self._error_prefix}: tester_method: parametric_null "
                f"{problem}. Use another tester_method, such as "
                f"within_rater_shuffle."
            )

    @cached_property
    def _record(self) -> NullVariance:
        return self._analyzer._null_variance()

    def _standard_error(self) -> float:
        return float(np.sqrt(self._record.variance))

    def _null_mean(self) -> float:
        return float(self._record.mean)

    def _result(
        self, point, null, p_value, reject
    ) -> ParametricNullTestResult:
        return ParametricNullTestResult(
            **self._shared_fields(point, null, p_value, reject),
            **self._normal_fields(point, null),
            null_variance_reference=self._record.reference,
        )
