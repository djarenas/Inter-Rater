"""Result for Gwet's AC1 analysis, weighted (AC2) or not."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING, ClassVar

import numpy as np

from ...not_computed import NotComputed
from ..agreement_parts import AgreementParts
from .point_estimate_result import GWET_2016_UNBALANCED_LABEL, PointEstimateResult

if TYPE_CHECKING:
    from ...data_profiles.balance_profile import BalanceProfile
    from ...data_profiles.rater_profile import RaterProfile
    from ...data_profiles.agreement_profile import AgreementProfile
    from ..ci_results.ci_result import CIResult

_ERROR_PREFIX = "[GwetsAC1Result] Error"
_TOL = 1e-9

# Why kappa_max is not computed for me. The analyzer passes it in.
KAPPA_MAX_NOT_COMPUTED = (
    "Gwet's AC1 takes chance from category shares pooled over all raters, "
    "which perfect agreement can always match, so the maximum is always 1"
)


@dataclass(frozen=True, kw_only=True)
class GwetsAC1Result(PointEstimateResult):
    """
    I am Gwet's AC1, with additional context. With weights I am AC2, the
    weighted AC1, and my printed data line says so.

    I inherit point_estimate, confidence_interval, parts, kappa_max and
    agreement_profile from PointEstimateResult, and balance_profile,
    rater_profile, ci_method, weights_type, weight_matrix and
    random_state from PanelResult.

    balance_profile tells users and visualizers whether the data was
    balanced.

    When is_exact is True, the data was balanced (constant raters per
    subject), where every reference gives the same formula. When False,
    I am Gwet's formula for missing ratings: Po and p_j averaged per
    subject, each subject divided by its own rater count (Gwet 2016,
    Appendix A). Not an approximation; my printed form names the source.

    My parts are Po and Pe, weighted as I am, and Pe must be Gwet's
    chance term on the category shares in my agreement profile (weighted
    by my matrix when I am), so the parts and the profile must come
    from the same data. kappa_max is always NotComputed: this chance term
    puts no limit below 1 on agreement.

    References
    ----------
    Gwet, K. L. (2016). Educational and Psychological Measurement, 76(4),
        609--637.

    Attributes
    ----------
    point_estimate : float
        The coefficient value (from PointEstimateResult).
    confidence_interval : CIResult
        The interval and an account of how it was produced: its bounds
        and alpha, and, for a bootstrap interval, the method asked for
        against the one that ran and the number of resamples that failed
        (from PointEstimateResult).
    parts : AgreementParts | NotComputed
        The observed and chance terms the point estimate is built from
        (from PointEstimateResult). For me: always AgreementParts, Po
        and Pe, weighted exactly when I am.
    kappa_max : float | NotComputed
        The largest value the coefficient could reach given the
        marginals it corrects for (from PointEstimateResult). For me:
        always NotComputed, with KAPPA_MAX_NOT_COMPUTED as the reason.
    agreement_profile : AgreementProfile
        Category prevalence, per-rater marginals, specific agreement,
        and the prevalence and bias indices where they apply (from
        PointEstimateResult).
    balance_profile : BalanceProfile
        How many ratings each subject has (from PanelResult). For me: my
        is_exact is True exactly when this profile is balanced.
    rater_profile : RaterProfile
        Who the raters are, how much each rated, how much each pair
        overlapped (from PanelResult).
    ci_method : str
        The interval method (from PanelResult). For me: "percentile" or
        "bca".
    weights_type : str
        The weighting: "identity" (unweighted), "linear", "quadratic" or
        "custom" (from PanelResult). For me: "identity" (AC1), or
        "linear", "quadratic" or "custom" (AC2).
    weight_matrix : list[list[float]] | None
        The weight matrix that was used, as nested lists; None exactly
        when weights_type is "identity" (from PanelResult).
    random_state : int | None
        The seed the analysis was run with; None exactly when my
        interval is parametric, which uses no random numbers (from
        PanelResult). For me: never None, since this coefficient has no
        parametric interval.

    Properties
    ----------
    is_exact : bool
        True when the data is balanced; False when Gwet's (2016) formula
        for missing ratings was used.
    """

    # Attribute declarations

    # What I am called: the config name, my printed name and my symbol.
    # Every other place that names this coefficient reads these.
    COEFFICIENT_NAME: ClassVar[str] = "gwet_ac1"
    PRINTED_NAME:     ClassVar[str] = "Gwet's AC1"
    SYMBOL:           ClassVar[str] = "AC1"
    CHANCE_MODEL:     ClassVar[str] = "gwet"
    _ACCEPTS_WEIGHTS: ClassVar[bool] = True

    # Inherited from parent class PanelResult
    balance_profile: BalanceProfile
    rater_profile: RaterProfile
    ci_method: str
    weights_type: str
    weight_matrix: list[list[float]] | None
    random_state: int | None

    # Inherited from parent class PointEstimateResult
    point_estimate: float
    confidence_interval: CIResult
    parts: AgreementParts
    kappa_max: NotComputed
    agreement_profile: AgreementProfile

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate Gwet's AC1 result attributes."""

        # Call parent validation (profiles, interval method, weighting,
        # point estimate and interval)
        try:
            super().__post_init__()
        except (ValueError, TypeError) as exc:
            raise type(exc)(f"{_ERROR_PREFIX}: {exc}") from exc

        self._check_parts_fit_gwet()

    def _check_parts_fit_gwet(self) -> None:
        """Po and Pe are always there, weighted as I am, Pe from my profile."""
        if not isinstance(self.parts, AgreementParts) or self.parts.kind != "agreement":
            raise TypeError(
                f"{_ERROR_PREFIX}: parts must be agreement parts (Po and Pe), "
                f"got {self.parts!r}"
            )
        weighted = self.weights_type != "identity"
        if self.parts.weighted != weighted:
            raise ValueError(
                f"{_ERROR_PREFIX}: parts.weighted is {self.parts.weighted} but "
                f"weights_type is '{self.weights_type}'"
            )
        if not isinstance(self.kappa_max, NotComputed):
            raise TypeError(
                f"{_ERROR_PREFIX}: kappa_max must be NotComputed for Gwet's "
                f"AC1 ({KAPPA_MAX_NOT_COMPUTED}), got {self.kappa_max!r}"
            )
        if math.isnan(self.parts.chance):
            return
        shares = list(self.agreement_profile.prevalence.values())
        n_categories = len(shares)
        pe = sum(p * (1 - p) for p in shares) / (n_categories - 1)
        if weighted:
            if self.weight_matrix is None:
                return
            matrix = np.asarray(self.weight_matrix, dtype=float)
            if matrix.shape != (n_categories, n_categories):
                raise ValueError(
                    f"{_ERROR_PREFIX}: weight_matrix is {matrix.shape[0]}x"
                    f"{matrix.shape[1]} but the agreement profile has "
                    f"{n_categories} categories"
                )
            pe *= float(matrix.sum()) / n_categories
        if abs(pe - self.parts.chance) > _TOL:
            raise ValueError(
                f"{_ERROR_PREFIX}: Pe is {self.parts.chance:.6f}, but the "
                f"agreement profile's category shares give {pe:.6f}; the parts "
                f"and the profile describe different data"
            )

    # Public API ------------------------------------------------------------- #

    # Printed form: see PointEstimateResult.__str__ ----------------------- #

    def _kappa_max_note(self) -> str:
        return "κ_max not computed (pooled shares)"

    def _data_line(self) -> str:
        exact = "exact formula" if self.is_exact else GWET_2016_UNBALANCED_LABEL
        weights = self._weights_phrase(self.weights_type)
        if self.weights_type != "identity":
            weights += " (AC2)"
        return (
            f"{self._subjects_phrase()}; {self._raters_phrase()}; "
            f"{weights}; {exact}"
        )

    def summary(self) -> dict:
        """
        Return point estimate, CI, bootstrap diagnostics, and AC1-specific
        metadata.

        Returns
        -------
        dict
            Keys from parent (including balance, ci_method, weights_type,
            weight_matrix) plus 'is_exact'.
        """
        result = super().summary()
        result.update({
            "is_exact": self.is_exact,
        })
        return result

    @property
    def is_exact(self) -> bool:
        """
        Whether the data was balanced, where every reference agrees on AC1.

        Returns True if data was balanced (constant raters per subject).
        Returns False on unbalanced data, where I am Gwet's (2016) formula
        for missing ratings.
        """
        return self.balance_profile.is_balanced
