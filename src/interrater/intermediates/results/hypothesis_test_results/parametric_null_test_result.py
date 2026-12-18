"""Result of the parametric null test."""

from __future__ import annotations

from dataclasses import dataclass
from typing import ClassVar

from .normal_theory_test_result import NormalTheoryTestResult


@dataclass(frozen=True, kw_only=True)
class ParametricNullTestResult(NormalTheoryTestResult):
    """
    I am the result of the z-test with a published null variance.

    Attributes
    ----------
    null_variance_reference : str
        Where the variance comes from, e.g. "Fleiss, Nee & Landis (1979),
        Eq. 12".
    """

    TESTER_METHOD: ClassVar[str] = "parametric_null"

    # Attribute declarations
    # Inherited from parent class NormalTheoryTestResult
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
    null_variance_reference: str

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate the inherited fields, then the reference."""
        super().__post_init__()
        reference = self.null_variance_reference
        if not isinstance(reference, str) or not reference.strip():
            raise ValueError(
                f"{self._error_prefix}: null_variance_reference must name "
                f"the formula's source, e.g. 'Fleiss, Nee & Landis (1979), "
                f"Eq. 12', got {reference!r}."
            )

    # Public API ------------------------------------------------------------- #

    @property
    def null_variance(self) -> float:
        """The published null variance: standard_error squared."""
        return float(self.standard_error) ** 2

    # Private helpers -------------------------------------------------------- #

    def _detail_lines(self) -> list[str]:
        lines = super()._detail_lines()
        lines.append(f"null variance: {self.null_variance_reference}")
        if self.null_mean != 0:
            lines.append(f"null mean {self.null_mean:.4f}")
        return lines

    def _summary_details(self) -> dict:
        details = super()._summary_details()
        details["null_variance"] = self.null_variance
        details["null_variance_reference"] = self.null_variance_reference
        return details
