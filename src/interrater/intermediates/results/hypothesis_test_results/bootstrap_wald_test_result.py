"""Result of the bootstrap Wald test."""

from __future__ import annotations

from dataclasses import dataclass
from typing import ClassVar

from .hypothesis_test_result import check_number
from .wald_test_result import WaldTestResult


@dataclass(frozen=True, kw_only=True)
class BootstrapWaldTestResult(WaldTestResult):
    """
    I am the result of the z-test whose SE is the SD of the bootstrap.

    The draws are the analyzer's, the same as its interval's.

    Attributes
    ----------
    n_bootstrap_requested : int
        The analyzer config's n_resamples.
    n_bootstrap_usable : int
        Draws whose coefficient was defined; at least 2.
    bootstrap_random_state : int
        The analyzer config's random_state.
    """

    TESTER_METHOD: ClassVar[str] = "bootstrap_wald"

    # Attribute declarations
    # Inherited from parent class WaldTestResult
    null_hypothesis: str
    coefficient_name: str
    weights_type: str
    weight_matrix: list[list[float]] | None
    point_estimate: float
    alternative: str
    alpha: float
    p_value: float
    reject_null: bool
    z_statistic: float
    standard_error: float
    null_mean: float
    # Populated at this level
    n_bootstrap_requested: int
    n_bootstrap_usable: int
    bootstrap_random_state: int

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate the inherited fields, then the draw counts and seed."""
        super().__post_init__()
        prefix = self._error_prefix
        for name in (
            "n_bootstrap_requested", "n_bootstrap_usable",
            "bootstrap_random_state",
        ):
            check_number(getattr(self, name), name, prefix, integer=True)
        if not 2 <= self.n_bootstrap_usable <= self.n_bootstrap_requested:
            raise ValueError(
                f"{prefix}: n_bootstrap_usable must be from 2 to "
                f"n_bootstrap_requested ({self.n_bootstrap_requested}), "
                f"got {self.n_bootstrap_usable}."
            )
        if self.bootstrap_random_state < 0:
            raise ValueError(
                f"{prefix}: bootstrap_random_state must be 0 or more, "
                f"got {self.bootstrap_random_state}."
            )

    # Private helpers -------------------------------------------------------- #

    def _detail_lines(self) -> list[str]:
        return super()._detail_lines() + [
            f"SE from {self.n_bootstrap_usable} of "
            f"{self.n_bootstrap_requested} bootstrap draws, seed "
            f"{self.bootstrap_random_state}, the interval's",
            "assumes the estimate is normal",
        ]

    def _summary_details(self) -> dict:
        details = super()._summary_details()
        details["n_bootstrap_requested"] = int(self.n_bootstrap_requested)
        details["n_bootstrap_usable"] = int(self.n_bootstrap_usable)
        details["bootstrap_random_state"] = int(self.bootstrap_random_state)
        return details
