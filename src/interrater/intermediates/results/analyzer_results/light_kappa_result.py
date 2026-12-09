"""Result for Light's kappa analysis."""

from __future__ import annotations

import math
from dataclasses import dataclass
from itertools import combinations
from typing import TYPE_CHECKING, ClassVar

import numpy as np

from ...not_computed import NotComputed
from ..agreement_parts import AgreementParts
from .individual_marginal_result import IndividualMarginalResult

if TYPE_CHECKING:
    from ...data_profiles.balance_profile import BalanceProfile
    from ...data_profiles.rater_profile import RaterProfile
    from ...data_profiles.agreement_profile import AgreementProfile
    from ..ci_results.ci_result import CIResult

_ERROR_PREFIX = "[LightKappaResult] Error"
_TOL = 1e-9

# Why parts and kappa_max are not computed for me. The analyzer passes them in.
PARTS_NOT_COMPUTED = (
    "Light's kappa is the mean of the pair kappas, not one Po and Pe; each "
    "pair's are in pair_parts"
)
KAPPA_MAX_NOT_COMPUTED = (
    "the pairs may not reach their ceilings together, so the mean of the "
    "pair ceilings is an upper bound, not the maximum; each pair's ceiling "
    "is in pair_kappa_max"
)


@dataclass(frozen=True, kw_only=True)
class LightKappaResult(IndividualMarginalResult):
    """
    I am Light's kappa: the mean of all C(n_raters, 2) pairwise
    Cohen's kappas.

    My parent is IndividualMarginalResult, the coefficients that keep
    each rater's own marginals. I inherit point_estimate,
    confidence_interval, parts, kappa_max and agreement_profile from
    PointEstimateResult, and balance_profile, rater_profile, ci_method,
    weights_type, weight_matrix and random_state from PanelResult.

    I am the headline number: one summary of average pairwise agreement.
    Spread and per-rater diagnostics belong to the pairwise permutation
    analyzer, which shows which raters are the problem. I am what you
    report when you want a single number.

    I exist only for complete data, where every rater rated every
    subject (Light 1971), so my rater profile must have a fill rate of
    1.

    I am not one Po and Pe, so my parts and kappa_max are NotComputed.
    Instead I carry each pair's: pair_parts holds every pair's Po and
    Pe, and pair_kappa_max its Cohen ceiling, both keyed by the pair's
    positions in rater_profile, e.g. (0, 2); the names are looked up
    there. I check that they cover every pair of positions, in order,
    that each pair's kappa is within its ceiling, and that the mean of
    the pair kappas (skipping undefined ones, as Light's kappa does) is
    my point estimate.

    At exactly two raters (n_pairs=1) I reduce to Cohen's unweighted
    kappa.

    I am always unweighted. Light (1971) defined the coefficient as the
    mean of unweighted pairwise kappas. My weights_type is always
    "identity".

    References
    ----------
    Light, R. J. (1971). Measures of response agreement for qualitative
        data: Some generalizations and alternatives. Psychological
        Bulletin, 76(5), 365--377.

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
        (from PointEstimateResult). For me: always NotComputed, with
        PARTS_NOT_COMPUTED as the reason.
    kappa_max : float | NotComputed
        The largest value the coefficient could reach given the
        marginals it corrects for (from PointEstimateResult). For me:
        always NotComputed, with KAPPA_MAX_NOT_COMPUTED as the reason.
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
    n_pairs : int
        Number of rater pairs: C(n_raters, 2).
    pair_parts : dict[tuple[int, int], AgreementParts]
        Each pair's Po and Pe, unweighted, keyed by the pair's positions
        in rater_profile.rater_names, e.g. (0, 2), in order. NaN terms
        for a pair sharing fewer than two subjects.
    pair_kappa_max : dict[tuple[int, int], float]
        Each pair's Cohen ceiling, same keys. NaN where the pair's kappa
        is.
    """

    # Attribute declarations

    # What I am called: the config name, my printed name and my symbol.
    # Every other place that names this coefficient reads these.
    COEFFICIENT_NAME: ClassVar[str] = "light_kappa"
    PRINTED_NAME:     ClassVar[str] = "Light's κ"
    SYMBOL:           ClassVar[str] = "κ"
    CHANCE_MODEL:     ClassVar[str] = "per_rater"

    # Inherited from parent class PanelResult
    balance_profile: BalanceProfile
    rater_profile: RaterProfile
    ci_method: str
    weights_type: str
    weight_matrix: list[list[float]] | None
    random_state: int | None

    # Inherited from parent class PointEstimateResult (through
    # IndividualMarginalResult)
    point_estimate: float
    confidence_interval: CIResult
    parts: NotComputed
    kappa_max: NotComputed
    agreement_profile: AgreementProfile

    # Populated at this level
    n_pairs: int
    pair_parts: dict[tuple[int, int], AgreementParts]
    pair_kappa_max: dict[tuple[int, int], float]

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate Light's kappa result attributes."""

        # Call parent validation (profiles, interval method, weighting,
        # point estimate and interval)
        try:
            super().__post_init__()
        except (ValueError, TypeError) as exc:
            raise type(exc)(f"{_ERROR_PREFIX}: {exc}") from exc

        # Validate n_pairs
        # bool is a subclass of int in Python (PEP 285), so True would pass as 1
        if isinstance(self.n_pairs, bool) or not isinstance(
            self.n_pairs, (int, np.integer)
        ):
            raise TypeError(
                f"{_ERROR_PREFIX}: n_pairs must be int, "
                f"got {type(self.n_pairs).__name__}"
            )
        # After the parent has checked rater_profile is a RaterProfile
        expected_pairs = self.rater_profile.n_raters * (self.rater_profile.n_raters - 1) // 2
        if self.n_pairs != expected_pairs:
            raise ValueError(
                f"{_ERROR_PREFIX}: n_pairs must be C(n_raters, 2) = "
                f"{expected_pairs}, got {self.n_pairs}"
            )

        self._check_pairs()

    def _check_pairs(self) -> None:
        """Complete data; every pair's parts and ceiling; their mean is my point."""
        if self.rater_profile.fill_rate != 1.0:
            raise ValueError(
                f"{_ERROR_PREFIX}: Light's kappa is for complete data, where "
                f"every rater rated every subject; rater_profile has a fill "
                f"rate of {self.rater_profile.fill_rate}"
            )
        for name in ("parts", "kappa_max"):
            if not isinstance(getattr(self, name), NotComputed):
                raise TypeError(
                    f"{_ERROR_PREFIX}: {name} must be NotComputed for Light's "
                    f"kappa; each pair's is in pair_{name}"
                )
        pairs = list(combinations(range(self.rater_profile.n_raters), 2))
        for name in ("pair_parts", "pair_kappa_max"):
            value = getattr(self, name)
            if not isinstance(value, dict):
                raise TypeError(
                    f"{_ERROR_PREFIX}: {name} must be a dict, "
                    f"got {type(value).__name__}"
                )
            if list(value) != pairs:
                raise ValueError(
                    f"{_ERROR_PREFIX}: {name} must have one entry for each "
                    f"pair of rater positions in rater_profile, in order: "
                    f"{pairs}, got {list(value)}"
                )

        kappas = []
        for pair in pairs:
            parts = self.pair_parts[pair]
            if not isinstance(parts, AgreementParts) or parts.kind != "agreement" or parts.weighted:
                raise TypeError(
                    f"{_ERROR_PREFIX}: pair_parts[{pair}] must be unweighted "
                    f"agreement parts (Po and Pe), got {parts!r}"
                )
            ceiling = self.pair_kappa_max[pair]
            # bool is a subclass of int in Python (PEP 285), so True would pass as 1
            if isinstance(ceiling, bool) or not isinstance(ceiling, (int, float, np.integer, np.floating)):
                raise TypeError(
                    f"{_ERROR_PREFIX}: pair_kappa_max[{pair}] must be a "
                    f"number, got {type(ceiling).__name__}"
                )
            kappa = parts.compute_coefficient()
            if math.isnan(kappa):
                continue
            if not math.isnan(ceiling) and kappa > ceiling + _TOL:
                raise ValueError(
                    f"{_ERROR_PREFIX}: pair {pair} has kappa {kappa:.6f} "
                    f"above its ceiling {ceiling:.6f}"
                )
            kappas.append(kappa)

        mean = float(np.mean(kappas)) if kappas else float("nan")
        if math.isnan(mean) or math.isnan(self.point_estimate):
            same = math.isnan(mean) and math.isnan(self.point_estimate)
        else:
            same = abs(mean - self.point_estimate) <= _TOL
        if not same:
            raise ValueError(
                f"{_ERROR_PREFIX}: the mean of the pair kappas is "
                f"{mean:.6f}, but the point estimate is {self.point_estimate:.6f}"
            )

    # Public API ------------------------------------------------------------- #

    # Printed form: see PointEstimateResult.__str__ ----------------------- #

    def _made_of_line(self) -> str:
        """The pair kappas the mean is made of, and where each pair's terms are."""
        kappas = [
            kappa
            for kappa in (
                p.compute_coefficient() for p in self.pair_parts.values()
            )
            if not math.isnan(kappa)
        ]
        where = "each pair's Po and Pe in pair_parts, κ_max in pair_kappa_max"
        if not kappas:
            return f"no pair kappa is defined; {where}"
        of = (
            f"{len(kappas)} pair kappas" if len(kappas) == self.n_pairs
            else f"{len(kappas)} of {self.n_pairs} pair kappas (the rest undefined)"
        )
        low, high = f"{min(kappas):.2f}", f"{max(kappas):.2f}"
        spread = f"all {low}" if low == high else f"{low} to {high}"
        return f"mean of {of}, {spread}; {where}"

    def _data_line(self) -> str:
        return (
            f"{self.balance_profile.n_subjects:,} subjects; "
            f"{self._raters_phrase()}, every rater rated every subject"
        )

    def summary(self) -> dict:
        """
        Return point estimate, CI, bootstrap diagnostics, and Light-specific
        metadata.

        Returns
        -------
        dict
            Keys from parent (including balance, ci_method, weights_type,
            weight_matrix) plus 'n_pairs' and 'pairs': one dict per pair
            with 'raters' (names), 'positions', its parts and its
            'kappa_max', as a permutation result gives its pairs.
        """
        result = super().summary()
        result.update({
            "n_pairs": self.n_pairs,
            "pairs": [
                {
                    "raters": [self.rater_profile.rater_names[i] for i in pair],
                    "positions": list(pair),
                    **self.pair_parts[pair].summary(),
                    "kappa_max": float(self.pair_kappa_max[pair]),
                }
                for pair in self.pair_parts
            ],
        })
        return result
