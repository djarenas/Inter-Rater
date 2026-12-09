"""Result for Conger's kappa analysis."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING, ClassVar

from ...not_computed import NotComputed
from ..agreement_parts import AgreementParts
from .individual_marginal_result import (
    IndividualMarginalResult,
    _same,
    _unweighted_pair_kappa_max,
)

if TYPE_CHECKING:
    from ...data_profiles.balance_profile import BalanceProfile
    from ...data_profiles.rater_profile import RaterProfile
    from ...data_profiles.agreement_profile import AgreementProfile
    from ..ci_results.ci_result import CIResult

_ERROR_PREFIX = "[CongerKappaResult] Error"

# Why kappa_max is not computed for 3 or more raters. The analyzer passes it in.
KAPPA_MAX_NOT_COMPUTED = (
    "with 3 or more raters the most agreement depends on fitting every "
    "rater's marginals at once, which has no simple formula; with 2 raters "
    "it is Cohen's"
)


@dataclass(frozen=True, kw_only=True)
class CongerKappaResult(IndividualMarginalResult):
    """
    I am Conger's kappa for any number of raters (n >= 2).

    My parent is IndividualMarginalResult, the coefficients that keep
    each rater's own marginals. I inherit point_estimate,
    confidence_interval, parts, kappa_max and agreement_profile from
    PointEstimateResult, and balance_profile, rater_profile, ci_method,
    weights_type, weight_matrix and random_state from PanelResult.

    Conger's kappa generalises Cohen's kappa to many raters while
    keeping individual marginals. At exactly two raters I reduce to
    Cohen's unweighted kappa. I am always unweighted (Conger (1980)
    defined the coefficient for nominal data only), so my weights_type
    is always "identity".

    I exist only for complete data, where every rater rated every
    subject (Conger 1980), so my rater profile must have a fill rate of
    1.

    My parts are Po and Pe, unweighted, and Pe must be Conger's chance
    term on the raters' marginals in my agreement profile. kappa_max is
    computed for two raters, where I am Cohen's kappa and his ceiling
    applies, and NotComputed for more.

    References
    ----------
    Conger, A. J. (1980). Integration and generalization of kappas for
        multiple raters. Psychological Bulletin, 88(2), 322--328.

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
        Cohen's ceiling with two raters; NotComputed with more, with
        KAPPA_MAX_NOT_COMPUTED as the reason.
    agreement_profile : AgreementProfile
        Category prevalence, per-rater marginals, specific agreement,
        and the prevalence and bias indices where they apply (from
        PointEstimateResult).
    balance_profile : BalanceProfile
        How many ratings each subject has (from PanelResult).
    rater_profile : RaterProfile
        Who the raters are, how much each rated, how much each pair
        overlapped (from PanelResult). For me: a fill rate of 1: every
        rater rated every subject.
    ci_method : str
        The interval method (from PanelResult). For me: "percentile" or
        "bca".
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
        PanelResult). For me: never None, since this coefficient has no
        parametric interval.
    """

    # Attribute declarations

    # What I am called: the config name, my printed name and my symbol.
    # Every other place that names this coefficient reads these.
    COEFFICIENT_NAME: ClassVar[str] = "conger_kappa"
    PRINTED_NAME:     ClassVar[str] = "Conger's κ"
    SYMBOL:           ClassVar[str] = "κ"
    CHANCE_MODEL:     ClassVar[str] = "per_rater"

    # Inherited from parent class PanelResult
    balance_profile: BalanceProfile
    rater_profile: RaterProfile
    ci_method: str
    weights_type: str
    weight_matrix: list[list[float]] | None
    random_state: int | None

    # Inherited from PointEstimateResult
    point_estimate: float
    confidence_interval: CIResult
    parts: AgreementParts
    kappa_max: float | NotComputed
    agreement_profile: AgreementProfile

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate Conger's kappa result attributes."""

        # Call parent validation (profiles, interval method, weighting,
        # point estimate and interval)
        try:
            super().__post_init__()
        except (ValueError, TypeError) as exc:
            raise type(exc)(f"{_ERROR_PREFIX}: {exc}") from exc

        self._check_parts_fit_conger()

    def _check_parts_fit_conger(self) -> None:
        """Complete data; Po and Pe fit the raters' marginals; kappa_max only for a pair."""
        if self.rater_profile.fill_rate != 1.0:
            raise ValueError(
                f"{_ERROR_PREFIX}: Conger's kappa is for complete data, where "
                f"every rater rated every subject; rater_profile has a fill "
                f"rate of {self.rater_profile.fill_rate}"
            )
        if not isinstance(self.parts, AgreementParts) or self.parts.kind != "agreement":
            raise TypeError(
                f"{_ERROR_PREFIX}: parts must be agreement parts (Po and Pe), "
                f"got {self.parts!r}"
            )
        if self.parts.weighted:
            raise ValueError(
                f"{_ERROR_PREFIX}: parts must be unweighted; weighted Conger's "
                f"kappa is not implemented"
            )
        pair = self.rater_profile.n_raters == 2
        if pair and isinstance(self.kappa_max, NotComputed):
            raise TypeError(
                f"{_ERROR_PREFIX}: kappa_max must be computed with 2 raters, "
                f"where Conger's kappa is Cohen's and his ceiling applies"
            )
        if not pair and not isinstance(self.kappa_max, NotComputed):
            raise TypeError(
                f"{_ERROR_PREFIX}: kappa_max must be NotComputed with "
                f"{self.rater_profile.n_raters} raters "
                f"({KAPPA_MAX_NOT_COMPUTED}), got {self.kappa_max!r}"
            )

        marginals = self._marginal_rows()
        if not math.isnan(self.parts.chance):
            pe = float((marginals.mean(axis=0) ** 2).sum()) - float(
                marginals.var(axis=0, ddof=1).sum()
            ) / marginals.shape[0]
            if not _same(pe, self.parts.chance):
                raise ValueError(
                    f"{_ERROR_PREFIX}: Pe is {self.parts.chance:.6f}, but "
                    f"Conger's chance term on the raters' marginals in the "
                    f"agreement profile is {pe:.6f}; the parts and the "
                    f"profile describe different data"
                )
        if pair and not math.isnan(self.point_estimate):
            ceiling = _unweighted_pair_kappa_max(marginals[0], marginals[1])
            if not _same(ceiling, self.kappa_max):
                raise ValueError(
                    f"{_ERROR_PREFIX}: kappa_max is {self.kappa_max:.6f}, but "
                    f"the raters' marginals allow {ceiling:.6f}"
                )

    # Printed form: see PointEstimateResult.__str__ ----------------------- #

    def _kappa_max_note(self) -> str:
        if isinstance(self.kappa_max, NotComputed):
            return "κ_max not computed (3 or more raters)"
        note = super()._kappa_max_note()
        return note if note == "κ_max undefined" else f"{note} (these raters' marginals)"

    def _data_line(self) -> str:
        return (
            f"{self.balance_profile.n_subjects:,} subjects; "
            f"{self._raters_phrase()}, every rater rated every subject"
        )
