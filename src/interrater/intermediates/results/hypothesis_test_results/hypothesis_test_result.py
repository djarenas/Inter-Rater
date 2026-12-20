"""Base result of a hypothesis test."""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import ClassVar

import numpy as np

from ...estimator_parts.weights import Weights

_ALTERNATIVES = ("greater", "less", "two-sided")


def check_number(value, name: str, prefix: str, *, integer=False) -> None:
    """Refuse a bool or a non-number with a TypeError."""
    kinds = (
        (int, np.integer) if integer
        else (int, float, np.integer, np.floating)
    )
    # bool is a subclass of int, so True would pass as 1
    if isinstance(value, bool) or not isinstance(value, kinds):
        kind = "an integer" if integer else "a number"
        raise TypeError(
            f"{prefix}: {name} must be {kind}, got {type(value).__name__}."
        )


@dataclass(frozen=True, kw_only=True)
class HypothesisTestResult(ABC):
    """
    I am the base of the hypothesis test results, one leaf per tester.

    Attributes
    ----------
    null_hypothesis : str
        The H₀ line, written by the tester.
    coefficient_name : str
        The coefficient tested, e.g. "fleiss_kappa".
    weights_type : str
        "identity" (unweighted), "linear", "quadratic" or "custom".
    weight_matrix : list[list[float]] | None
        None exactly when weights_type is "identity".
    point_estimate : float
        The observed coefficient. NaN is refused.
    alternative : str
        "greater", "less" or "two-sided".
    alpha : float
        Significance level, in (0, 1).
    p_value : float
        In [0, 1].
    reject_null : bool
        Must agree with p_value < alpha.
    """

    # Set by each leaf
    TESTER_METHOD: ClassVar[str]

    # Attribute declarations
    # Populated at this level
    null_hypothesis: str
    coefficient_name: str
    weights_type: str
    weight_matrix: list[list[float]] | None
    point_estimate: float
    alternative: str
    alpha: float
    p_value: float
    reject_null: bool

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate the fields every test has."""
        from ..analyzer_results import COEFFICIENT_RESULTS

        prefix = self._error_prefix
        if "TESTER_METHOD" not in type(self).__dict__:
            raise TypeError(f"{prefix}: {type(self).__name__} is abstract.")
        if (
            not isinstance(self.null_hypothesis, str)
            or not self.null_hypothesis.strip()
        ):
            raise ValueError(
                f"{prefix}: null_hypothesis must state H₀, "
                f"got {self.null_hypothesis!r}."
            )
        if self.coefficient_name not in COEFFICIENT_RESULTS:
            raise ValueError(
                f"{prefix}: coefficient_name must be one of "
                f"{sorted(COEFFICIENT_RESULTS)}, "
                f"got {self.coefficient_name!r}."
            )
        Weights.check_weights(
            self.weights_type, self.weight_matrix,
            COEFFICIENT_RESULTS[self.coefficient_name]._ACCEPTS_WEIGHTS,
            prefix,
        )
        check_number(self.point_estimate, "point_estimate", prefix)
        # Every comparison with NaN is False, so a test of it would count
        # nothing as extreme and report p = 0
        if np.isnan(self.point_estimate):
            raise ValueError(
                f"{prefix}: the coefficient is undefined (NaN) on these "
                f"ratings, so there is no agreement to test. This happens "
                f"when, for example, every rating is in the same category."
            )
        if self.alternative not in _ALTERNATIVES:
            raise ValueError(
                f"{prefix}: alternative must be one of "
                f"{list(_ALTERNATIVES)}, got {self.alternative!r}."
            )
        check_number(self.alpha, "alpha", prefix)
        if not 0 < self.alpha < 1:
            raise ValueError(
                f"{prefix}: alpha must be in (0, 1), got {self.alpha}."
            )
        check_number(self.p_value, "p_value", prefix)
        if not 0 <= self.p_value <= 1:
            raise ValueError(
                f"{prefix}: p_value must be in [0, 1], got {self.p_value}."
            )
        if not isinstance(self.reject_null, bool):
            raise TypeError(
                f"{prefix}: reject_null must be bool, "
                f"got {type(self.reject_null).__name__}."
            )
        # At p_value == alpha either decision is accepted
        if (self.p_value < self.alpha) != self.reject_null and (
            self.p_value != self.alpha
        ):
            raise ValueError(
                f"{prefix}: reject_null is {self.reject_null} but p_value "
                f"is {self.p_value} and alpha {self.alpha}."
            )

    # Public API ------------------------------------------------------------- #

    @abstractmethod
    def null_reference(self):
        """What the observed value is compared against, for plotting."""

    def __str__(self) -> str:
        """
        One line: H₀, p, how it was tested, the decision.

        Example::

            H₀: Fleiss' κ = 0, greater p = 0.000200 (within_rater_shuffle:
            5000 draws, seed 42), reject at α = 0.05
        """
        if self.p_value < 0.000001:
            p_text = f"{self.alternative} p < 0.000001"
        else:
            p_text = f"{self.alternative} p = {self.p_value:.6f}"
        decision = "reject" if self.reject_null else "fail to reject"
        details = ", ".join(self._detail_lines())
        return (
            f"{self.null_hypothesis}, {p_text} ({self.TESTER_METHOD}: "
            f"{details}), {decision} at α = {self.alpha}"
        )

    def summary(self) -> dict:
        """Every field as plain types, with tester_method and the version."""
        from ..panel_result import _package_version

        result = {
            "_package_version": _package_version(),
            "tester_method": self.TESTER_METHOD,
            "null_hypothesis": self.null_hypothesis,
            "coefficient_name": self.coefficient_name,
            "weights_type": self.weights_type,
            "weight_matrix": self.weight_matrix,
            "point_estimate": float(self.point_estimate),
            "alternative": self.alternative,
            "alpha": float(self.alpha),
            "p_value": float(self.p_value),
            "reject_null": self.reject_null,
        }
        result.update(self._summary_details())
        return result

    # Private helpers -------------------------------------------------------- #

    @property
    def _error_prefix(self) -> str:
        return f"[{type(self).__name__}] Error"

    @abstractmethod
    def _detail_lines(self) -> list[str]:
        """How the test was done, for the parenthesis in ``__str__``."""

    @abstractmethod
    def _summary_details(self) -> dict:
        """The branch's own fields, as plain types."""
