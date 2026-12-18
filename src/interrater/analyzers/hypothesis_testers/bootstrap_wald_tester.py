"""The z-test whose SE is the SD of the analyzer's bootstrap."""

from __future__ import annotations

from typing import ClassVar

import numpy as np

from ..configs.hypothesis_test_configs import BootstrapWaldTestConfig
from ...intermediates.results.hypothesis_test_results import (
    BootstrapWaldTestResult,
)
from .wald_tester import WaldTester


class BootstrapWaldTester(WaldTester):
    """
    I test with SE = the SD (ddof 1) of the analyzer's bootstrap draws, the
    same draws as its interval.
    """

    TESTER_METHOD: ClassVar[str] = "bootstrap_wald"
    CONFIG_CLASS: ClassVar[type] = BootstrapWaldTestConfig
    RESULT_CLASS: ClassVar[type] = BootstrapWaldTestResult

    def _check_data(self) -> None:
        """Refuse an analyzer config that makes no bootstrap draws."""
        if self._analyzer.config.ci_method == "parametric_null":
            raise ValueError(
                f"{self._error_prefix}: tester_method: bootstrap_wald takes "
                f"its SE from the analyzer's bootstrap, but ci_method: "
                f"parametric_null makes no draws. Use ci_method: percentile "
                f"or bca."
            )

    def _usable_draws(self) -> np.ndarray:
        draws = self._analyzer._bootstrap_draws
        return draws[~np.isnan(draws)]

    def _standard_error(self) -> float:
        usable = self._usable_draws()
        if usable.size < 2:
            raise ValueError(
                f"{self._error_prefix}: {usable.size} bootstrap draws gave a "
                f"defined coefficient; an SE needs at least 2."
            )
        return float(np.std(usable, ddof=1))

    def _result(self, point, null, p_value, reject) -> BootstrapWaldTestResult:
        config = self._analyzer.config
        return BootstrapWaldTestResult(
            **self._shared_fields(point, null, p_value, reject),
            **self._normal_fields(point, null),
            n_bootstrap_requested=config.n_resamples,
            n_bootstrap_usable=int(self._usable_draws().size),
            bootstrap_random_state=config.random_state,
        )
