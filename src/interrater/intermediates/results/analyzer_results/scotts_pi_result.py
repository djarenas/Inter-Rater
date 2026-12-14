"""Result for Scott's pi analysis."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING, ClassVar

from ...not_computed import NotComputed
from ..agreement_parts import AgreementParts
from .point_estimate_result import PointEstimateResult

if TYPE_CHECKING:
    from ...data_profiles.balance_profile import BalanceProfile
    from ...data_profiles.rater_profile import RaterProfile
    from ...data_profiles.agreement_profile import AgreementProfile
    from ..ci_results.ci_result import CIResult

_ERROR_PREFIX = "[ScottsPiResult] Error"
_TOL = 1e-9
# Printed on unbalanced data, where my formula is an approximation
UNBALANCED_DATA_LABEL = "approximation (unbalanced data)"

# Why kappa_max is not computed for me. The analyzer passes it in.
KAPPA_MAX_NOT_COMPUTED = (
    "Scott's pi corrects with category shares pooled over both raters, "
    "so perfect agreement is always possible and the maximum is always 1"
)


@dataclass(frozen=True, kw_only=True)
class ScottsPiResult(PointEstimateResult):
    """
    I am Scott's pi, with additional context.

    I inherit point_estimate, confidence_interval, parts, kappa_max and
    agreement_profile from PointEstimateResult, and balance_profile,
    rater_profile, ci_method, weights_type, weight_matrix and
    random_state from PanelResult.

    Scott's pi takes exactly two raters, and every subject is rated at
    least twice, so both raters rate every subject: the data is always
    balanced and is_exact is always True. is_exact is kept for
    consistency with Fleiss' kappa.

    At two raters Scott's pi equals Fleiss' kappa. It keeps its own
    result for historical reasons, as ScottsAnalyzer explains: to honour
    Scott's (1955) contribution and the papers that cite him, and to give
    a clear two-rater entry point.

    My parts are Po and Pe, unweighted, and Pe must be the sum of
    squared category shares in my agreement profile, so the parts and
    the profile must come from the same data. kappa_max is always
    NotComputed: pooled shares put no limit below 1 on agreement.

    References
    ----------
    Scott, W. A. (1955). Reliability of content analysis: The case of
        nominal scale coding. Public Opinion Quarterly, 19(3), 321--325.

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
        and Pe, unweighted.
    kappa_max : float | NotComputed
        The largest value the coefficient could reach given the
        marginals it corrects for (from PointEstimateResult). For me:
        always NotComputed, with KAPPA_MAX_NOT_COMPUTED as the reason.
    agreement_profile : AgreementProfile
        Category prevalence, per-rater marginals, specific agreement,
        and the prevalence and bias indices where they apply (from
        PointEstimateResult).
    balance_profile : BalanceProfile
        How many ratings each subject has (from PanelResult). For me:
        always balanced.
    rater_profile : RaterProfile
        Who the raters are, how much each rated, how much each pair
        overlapped (from PanelResult).
    ci_method : str
        The interval method (from PanelResult). For me: "percentile",
        "bca" or "parametric_null".
    weights_type : str
        The weighting: "identity" (unweighted), "linear", "quadratic" or
        "custom" (from PanelResult). For me: always "identity".
    weight_matrix : list[list[float]] | None
        The weight matrix that was used, as nested lists; None exactly
        when weights_type is "identity" (from PanelResult). For me:
        always None.
    random_state : int | None
        The seed the analysis was run with; None exactly when my
        interval is parametric, which uses no random numbers (from
        PanelResult).

    Properties
    ----------
    is_exact : bool
        Always True: the data is always balanced (see above).
    """

    # Attribute declarations

    # What I am called: the config name, my printed name and my symbol.
    # Every other place that names this coefficient reads these.
    COEFFICIENT_NAME: ClassVar[str] = "scotts_pi"
    PRINTED_NAME:     ClassVar[str] = "Scott's π"
    SYMBOL:           ClassVar[str] = "π"
    CHANCE_MODEL:     ClassVar[str] = "pooled"
    _CI_METHODS: ClassVar[frozenset[str]] = frozenset(
        {"percentile", "bca", "parametric_null"}
    )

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
        """Validate Scott's pi result attributes."""

        # Call parent validation (profiles, interval method, weighting,
        # point estimate and interval)
        try:
            super().__post_init__()
        except (ValueError, TypeError) as exc:
            raise type(exc)(f"{_ERROR_PREFIX}: {exc}") from exc

        self._check_parts_fit_scott()

    def _check_parts_fit_scott(self) -> None:
        """Po and Pe are always there, unweighted, Pe from my profile."""
        if not isinstance(self.parts, AgreementParts) or self.parts.kind != "agreement":
            raise TypeError(
                f"{_ERROR_PREFIX}: parts must be agreement parts (Po and Pe), "
                f"got {self.parts!r}"
            )
        if self.parts.weighted:
            raise ValueError(
                f"{_ERROR_PREFIX}: parts must be unweighted; Scott's pi has "
                f"no weighted form"
            )
        if not isinstance(self.kappa_max, NotComputed):
            raise TypeError(
                f"{_ERROR_PREFIX}: kappa_max must be NotComputed for Scott's "
                f"pi ({KAPPA_MAX_NOT_COMPUTED}), got {self.kappa_max!r}"
            )
        if math.isnan(self.parts.chance):
            return
        pe = sum(p * p for p in self.agreement_profile.prevalence.values())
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
        exact = "exact formula" if self.is_exact else UNBALANCED_DATA_LABEL
        return f"{self._subjects_phrase()}; {self._raters_phrase()}; {exact}"

    def summary(self) -> dict:
        """
        Return point estimate, CI, bootstrap diagnostics, and Scott-specific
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
        Whether this is the exact Scott formula: always True, since two
        raters who both rate every subject give balanced data.
        """
        return self.balance_profile.is_balanced
