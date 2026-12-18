"""Result of a test that takes p from a normal z."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .hypothesis_test_result import HypothesisTestResult, check_number


@dataclass(frozen=True, kw_only=True)
class NormalTheoryTestResult(HypothesisTestResult):
    """
    I am the abstract base of the z-test results.

    Attributes
    ----------
    z_statistic : float
        (point_estimate - null_mean) / standard_error.
    standard_error : float
        Above 0.
    null_mean : float
        The coefficient's mean under H₀.
    """

    # Attribute declarations
    # Inherited from parent class HypothesisTestResult
    null_hypothesis: str
    coefficient_name: str
    weights_type: str
    weight_matrix: list[list[float]] | None
    point_estimate: float
    alternative: str
    alpha: float
    p_value: float
    reject_null: bool
    # Populated at this level
    z_statistic: float
    standard_error: float
    null_mean: float

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate the shared fields, then that z and p follow from them."""
        super().__post_init__()
        prefix = self._error_prefix
        for name in ("z_statistic", "standard_error", "null_mean"):
            check_number(getattr(self, name), name, prefix)
        if not (np.isfinite(self.standard_error) and self.standard_error > 0):
            raise ValueError(
                f"{prefix}: standard_error must be finite and above 0, "
                f"got {self.standard_error}."
            )
        z = (self.point_estimate - self.null_mean) / self.standard_error
        if not np.isclose(self.z_statistic, z, rtol=1e-9, atol=1e-12):
            raise ValueError(
                f"{prefix}: z_statistic ({self.z_statistic}) does not "
                f"follow from (point_estimate - null_mean) / "
                f"standard_error = {z}."
            )
        p = self.compute_p_value(self.z_statistic, self.alternative)
        if not np.isclose(self.p_value, p, rtol=1e-9, atol=1e-12):
            raise ValueError(
                f"{prefix}: p_value ({self.p_value}) does not follow from "
                f"z for alternative={self.alternative!r}, which gives {p}."
            )

    # Public API ------------------------------------------------------------- #

    @staticmethod
    def compute_p_value(z: float, alternative: str) -> float:
        """The normal p-value of z: upper, lower, or twice the smaller tail."""
        from scipy import stats

        if alternative == "greater":
            return float(stats.norm.sf(z))
        if alternative == "less":
            return float(stats.norm.cdf(z))
        return float(min(1.0, 2.0 * stats.norm.sf(abs(z))))

    def null_reference(self):
        """The normal distribution under H₀, as a frozen scipy.stats.norm."""
        from scipy import stats

        return stats.norm(loc=self.null_mean, scale=self.standard_error)

    # Private helpers -------------------------------------------------------- #

    def _detail_lines(self) -> list[str]:
        return [
            f"z = {self.z_statistic:.2f}",
            f"SE = {self.standard_error:.4f}",
        ]

    def _summary_details(self) -> dict:
        return {
            "z_statistic": float(self.z_statistic),
            "standard_error": float(self.standard_error),
            "null_mean": float(self.null_mean),
        }
