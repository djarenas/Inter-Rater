"""Result for Krippendorff's alpha analysis."""

from __future__ import annotations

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

_ERROR_PREFIX = "[KrippendorffAlphaResult] Error"

# Why kappa_max is not computed for me. The analyzer passes it in.
KAPPA_MAX_NOT_COMPUTED = (
    "Krippendorff's alpha takes expected disagreement from all ratings "
    "pooled, so perfect agreement is always possible and the maximum is "
    "always 1"
)


@dataclass(frozen=True, kw_only=True)
class KrippendorffAlphaResult(PointEstimateResult):
    """
    I am Krippendorff's alpha, weighted or unweighted, with additional
    context.

    I inherit point_estimate, confidence_interval, parts, kappa_max and
    agreement_profile from PointEstimateResult, and balance_profile,
    rater_profile, ci_method, weights_type, weight_matrix and
    random_state from PanelResult.

    balance_profile tells users and visualizers about the balance
    structure of the data.

    Unlike the kappa family, alpha handles unbalanced data natively via
    pair-pooling: a subject rated by six raters contributes fifteen
    pairs and one rated by two contributes a single pair. There is no
    approximation involved: the unbalanced formula *is* the formula. So
    is_exact is always True, and the balance profile is informational
    context rather than a correctness flag.

    Alpha measures disagreement rather than agreement:

        alpha = 1 - Do / De

    This is not the same expression as (Po - Pe) / (1 - Pe) rearranged.
    The two use different units (pairs pooled vs. subjects averaged) and
    different chance models (finite-sample permutation vs. population
    rates).

    weights_type is on me (not just on the config) because weighted and
    unweighted alpha are different statistics with different
    interpretations. A result must be self-describing.

    My parts are Do and De, the observed and expected disagreement, and
    they are weighted exactly when I am. Unlike the kappa family, De is
    not checked against my agreement profile: De pools every pairable
    rating, while the profile's shares are averaged per subject, and the
    two differ on unbalanced data. kappa_max is always NotComputed.

    With ordered categories and quadratic weights on an evenly spaced
    scale, I am Krippendorff's interval alpha: the quadratic cost is the
    squared distance between categories divided by its largest value, and
    alpha does not change when every distance is scaled by the same
    constant. Squared rank distance is also what Hughes (2021) gives for
    ordinal data. Krippendorff's frequency-based ordinal distance and his
    ratio distance are not implemented.

    My interval resamples subjects, each with all its ratings, and
    recomputes me on every resample, as for every coefficient in this
    package. Krippendorff's own bootstrap resamples pairs of ratings
    instead, and so does not take the dependence between raters into
    account; Zapf et al. (2016) found its coverage well below the nominal
    level and used the subject bootstrap. My interval therefore will not
    match one from Krippendorff's software, while my point estimate will.
    My printed form says so: "subjects resampled, not pairs".

    References
    ----------
    Hughes, J. (2021). krippendorffsalpha: An R package for measuring
        agreement using Krippendorff's alpha coefficient. The R Journal,
        13(1), 413--425.
    Zapf, A., Castell, S., Morawietz, L., & Karch, A. (2016). Measuring
        inter-rater reliability for nominal data -- which coefficients and
        confidence intervals are appropriate? BMC Medical Research
        Methodology, 16, 93.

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
        (from PointEstimateResult). For me: always AgreementParts, Do
        and De, kind "disagreement", weighted exactly when I am.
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
        informational only; alpha handles both balanced and unbalanced
        data exactly.
    rater_profile : RaterProfile
        Who the raters are, how much each rated, how much each pair
        overlapped (from PanelResult).
    ci_method : str
        The interval method (from PanelResult). For me: "percentile" or
        "bca".
    weights_type : str
        The weighting: "identity" (unweighted), "linear", "quadratic" or
        "custom" (from PanelResult).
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
        Always True: alpha handles unbalanced data exactly.
    """

    # Attribute declarations

    # What I am called: the config name, my printed name and my symbol.
    # Every other place that names this coefficient reads these.
    COEFFICIENT_NAME: ClassVar[str] = "krippendorff_alpha"
    PRINTED_NAME:     ClassVar[str] = "Krippendorff's α"
    SYMBOL:           ClassVar[str] = "α"
    CHANCE_MODEL:     ClassVar[str] = "krippendorff"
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
        """Validate Krippendorff's alpha result attributes."""

        # Call parent validation (profiles, interval method, weighting,
        # point estimate and interval)
        try:
            super().__post_init__()
        except (ValueError, TypeError) as exc:
            raise type(exc)(f"{_ERROR_PREFIX}: {exc}") from exc

        self._check_parts_fit_alpha()

    def _check_parts_fit_alpha(self) -> None:
        """Do and De are always there, weighted as I am."""
        if not isinstance(self.parts, AgreementParts) or self.parts.kind != "disagreement":
            raise TypeError(
                f"{_ERROR_PREFIX}: parts must be disagreement parts (Do and "
                f"De), got {self.parts!r}"
            )
        weighted = self.weights_type != "identity"
        if self.parts.weighted != weighted:
            raise ValueError(
                f"{_ERROR_PREFIX}: parts.weighted is {self.parts.weighted} but "
                f"weights_type is '{self.weights_type}'"
            )
        if not isinstance(self.kappa_max, NotComputed):
            raise TypeError(
                f"{_ERROR_PREFIX}: kappa_max must be NotComputed for "
                f"Krippendorff's alpha ({KAPPA_MAX_NOT_COMPUTED}), "
                f"got {self.kappa_max!r}"
            )

    # Public API -------------------------------------------------------------  #

    # Printed form: see PointEstimateResult.__str__ ----------------------- #

    def _kappa_max_note(self) -> str:
        return "κ_max not computed (pooled ratings)"

    def _data_line(self) -> str:
        # Alpha is exact on unbalanced data too. Said so explicitly, so that
        # a reader used to Fleiss' "approximation (unbalanced data)" does not
        # assume the same here.
        exact = (
            "exact formula" if self.balance_profile.is_balanced
            else "exact formula (unbalanced data)"
        )
        # Every interval of mine is a bootstrap over subjects, which is not
        # how Krippendorff's own software resamples (see my docstring)
        return (
            f"{self._subjects_phrase()}; {self._raters_phrase()}; "
            f"{self._weights_phrase(self.weights_type)}; {exact}; "
            f"subjects resampled, not pairs"
        )

    def summary(self) -> dict:
        """
        Return point estimate, CI, bootstrap diagnostics, and alpha-specific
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
        Whether this is the exact formula or an approximation.

        Always returns True for Krippendorff's alpha. Alpha handles
        unbalanced data natively via pair-pooling; the unbalanced
        formula is the formula, not an approximation. The balance
        profile is available for informational context but does not
        affect the correctness of the result.
        """
        return True
