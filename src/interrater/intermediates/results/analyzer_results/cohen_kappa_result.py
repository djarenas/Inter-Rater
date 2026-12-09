"""Result for Cohen's kappa analysis."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING, ClassVar

import numpy as np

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

_ERROR_PREFIX = "[CohenKappaResult] Error"


@dataclass(frozen=True, kw_only=True)
class CohenKappaResult(IndividualMarginalResult):
    """
    I am Cohen's kappa, weighted or unweighted, for one pair of raters.

    My parent is IndividualMarginalResult, the coefficients that keep
    each rater's own marginals. I inherit point_estimate,
    confidence_interval, parts, kappa_max and agreement_profile from
    PointEstimateResult, and balance_profile, rater_profile, ci_method,
    weights_type, weight_matrix and random_state from PanelResult.

    Weighted and unweighted Cohen's kappa are different statistics with
    different interpretations, so my weights_type travels with me, not
    just with the config. A result must be self-describing.

    I am computed on the subjects both raters rated, so my data is
    always balanced.

    My parts attribute holds Po and Pe, weighted exactly when I am, and
    kappa_max is always computed: two raters' marginals cap their
    agreement (Cohen 1960). I check both against the two raters'
    marginals in my agreement profile. Pe and the unweighted kappa_max
    follow directly from those marginals, so I recompute them. The
    weighted kappa_max does not: the analyzer finds it by searching
    every agreement table with these marginals for the one with the most
    weighted agreement, a search I do not repeat. I check it only
    through kappa <= kappa_max.

    References
    ----------
    Cohen, J. (1960). A coefficient of agreement for nominal scales.
        Educational and Psychological Measurement, 20(1), 37--46.
    Cohen, J. (1968). Weighted kappa: Nominal scale agreement provision
        for scaled disagreement or partial credit. Psychological Bulletin,
        70(4), 213--220.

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
        and Pe.
    kappa_max : float | NotComputed
        The largest value the coefficient could reach given the
        marginals it corrects for (from PointEstimateResult). For me:
        always a float, the ceiling these two raters' marginals allow;
        NaN when kappa itself is undefined.
    agreement_profile : AgreementProfile
        Category prevalence, per-rater marginals, specific agreement,
        and the prevalence and bias indices where they apply (from
        PointEstimateResult).
    balance_profile : BalanceProfile
        How many ratings each subject has (from PanelResult). For me:
        always balanced.
    rater_profile : RaterProfile
        Who the raters are, how much each rated, how much each pair
        overlapped (from PanelResult). For me: the two raters.
    ci_method : str
        The interval method (from PanelResult). For me: "percentile",
        "bca" or "parametric_null".
    weights_type : str
        The weighting: "identity" (unweighted), "linear", "quadratic" or
        "custom" (from PanelResult).
    weight_matrix : list[list[float]] | None
        The weight matrix that was used, as nested lists; None exactly
        when weights_type is "identity" (from PanelResult).
    random_state : int | None
        The seed the analysis was run with; None exactly when my
        interval is parametric, which uses no random numbers (from
        PanelResult).
    """

    # Attribute declarations

    # What I am called: the config name, my printed name and my symbol.
    # Every other place that names this coefficient reads these.
    COEFFICIENT_NAME: ClassVar[str] = "cohen_kappa"
    PRINTED_NAME:     ClassVar[str] = "Cohen's κ"
    SYMBOL:           ClassVar[str] = "κ"
    CHANCE_MODEL:     ClassVar[str] = "per_rater"
    _CI_METHODS: ClassVar[frozenset[str]] = frozenset(
        {"percentile", "bca", "parametric_null"}
    )
    _ACCEPTS_WEIGHTS: ClassVar[bool] = True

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
    kappa_max: float
    agreement_profile: AgreementProfile

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate Cohen's kappa result attributes."""

        # Call parent validation (profiles, interval method, weighting,
        # point estimate and interval)
        try:
            super().__post_init__()
        except (ValueError, TypeError) as exc:
            raise type(exc)(f"{_ERROR_PREFIX}: {exc}") from exc

        self._check_parts_fit_cohen()

    def _check_parts_fit_cohen(self) -> None:
        """Po, Pe and kappa_max fit the two raters' marginals."""
        if self.rater_profile.n_raters != 2:
            raise ValueError(
                f"{_ERROR_PREFIX}: Cohen's kappa is for one pair of raters, "
                f"got {self.rater_profile.n_raters}"
            )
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
        if isinstance(self.kappa_max, NotComputed):
            raise TypeError(
                f"{_ERROR_PREFIX}: kappa_max must be computed for Cohen's "
                f"kappa: two raters' marginals always cap it (Cohen 1960)"
            )
        if math.isnan(self.point_estimate):
            return

        p_a, p_b = self._marginal_rows()
        if not weighted:
            pe = float((p_a * p_b).sum())
        elif self.weight_matrix is not None:
            pe = float(p_a @ np.asarray(self.weight_matrix, dtype=float) @ p_b)
        else:
            return
        if not _same(pe, self.parts.chance):
            raise ValueError(
                f"{_ERROR_PREFIX}: Pe is {self.parts.chance:.6f}, but the "
                f"raters' marginals in the agreement profile give {pe:.6f}; "
                f"the parts and the profile describe different data"
            )
        if not weighted:
            ceiling = _unweighted_pair_kappa_max(p_a, p_b)
            if not _same(ceiling, self.kappa_max):
                raise ValueError(
                    f"{_ERROR_PREFIX}: kappa_max is {self.kappa_max:.6f}, but "
                    f"the raters' marginals allow {ceiling:.6f}"
                )

    # Printed form: see PointEstimateResult.__str__ ----------------------- #

    def _kappa_max_note(self) -> str:
        note = super()._kappa_max_note()
        return note if note == "κ_max undefined" else f"{note} (these raters' marginals)"

    def _data_line(self) -> str:
        return (
            f"{self._subjects_phrase()}; "
            f"{self._weights_phrase(self.weights_type)}"
        )
