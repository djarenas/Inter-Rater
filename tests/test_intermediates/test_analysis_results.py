"""
Tests for the results sub-package.

One test file for one sub-package. Replaces the four previous test files
(test_point_estimate_result.py, test_hypothesis_test_result.py,
test_permutation_results.py, test_coefficient_results.py) and adds
coverage for SubsetPermutationResult and MultiKSubsetResult.

Tests are grouped by class in hierarchy order:

  PointEstimateResult
  HypothesisTestResult (standalone -- not a PanelResult)
  PermutationResult
  PairwisePermutationResult (with accessor method)
  SubsetPermutationResult (with accessor method)
  MultiKSubsetResult (with container protocol)
  Eight coefficient result classes

Each class section: Construction → Validation → __str__ → summary().
Hand-verifiable values throughout. No randomness.
"""

import dataclasses
import itertools
import math
import warnings

import numpy as np
import pandas as pd
import pytest

from interrater.intermediates.results import (
    PanelResult,
    PointEstimateResult,
    HypothesisTestResult,
    FleissKappaResult,
    ScottsPiResult,
    GwetsAC1Result,
    BrennanPredigerResult,
    KrippendorffAlphaResult,
    CohenKappaResult,
    CongerKappaResult,
)
from interrater.intermediates.results.analyzer_results.individual_marginal_result import (
    IndividualMarginalResult,
)
from interrater.intermediates.results.analyzer_results.light_kappa_result import (
    LightKappaResult,
)
from interrater.intermediates.results.permutation_results.permutation_result import (
    PermutationResult,
)
from interrater.intermediates.results.permutation_results.pairwise_permutation_result import (
    PairwisePermutationResult,
)
from interrater.intermediates.results.permutation_results.subset_permutation_result import (
    SubsetPermutationResult,
)
from interrater.intermediates.results.permutation_results.multi_k_subset_result import (
    MultiKSubsetResult,
)
from interrater.intermediates.results.ci_results import (
    BCABootstrapCIResult,
    BootstrapCIResult,
    EmptyBootstrapCIResult,
    ParametricCIResult,
    PercentileBootstrapCIResult,
)
from interrater.analyzers.ci_methods import percentile_ci
from fixtures.from_counts import ratings_from_counts
from interrater.intermediates.data_profiles.balance_profile import BalanceProfile
from interrater.intermediates.data_profiles.agreement_profile import AgreementProfile
from interrater.intermediates.data_profiles.rater_profile import RaterProfile
from interrater.intermediates.data_profiles.rater_shared_matrix import RaterSharedMatrix
from interrater.intermediates.not_computed import NotComputed
from interrater.intermediates.results import AgreementParts
from interrater.semantics.categories import UnorderedCategories
from interrater.semantics.ratings_semantics import RatingsSemantics

from fixtures.through_cleaner import clean_ratings

from .conftest import BALANCED_NIJ, UNBALANCED_NIJ


# -- Helpers ----------------------------------------------------------------- #


_PROFILE = AgreementProfile.build_from_ratings(ratings_from_counts(BALANCED_NIJ))

def _raters(
    n_raters: int = 3, n_per_rater=None, n_subjects: int = 4, names=None,
) -> RaterProfile:
    """
    The raters of a small panel: rater0, rater1, ... (or ``names``), on
    n_subjects subjects.

    Each rated every subject unless ``n_per_rater`` says otherwise. A pair's
    overlap is the smaller of its two counts, which is always possible.
    """
    per = np.array([n_subjects] * n_raters if n_per_rater is None else n_per_rater)
    return RaterProfile(
        rater_names=tuple(names) if names else tuple(f"rater{i}" for i in range(n_raters)),
        n_subjects=n_subjects,
        n_per_rater=per,
        rater_overlap=RaterSharedMatrix(shared=np.minimum.outer(per, per)),
    )


# _PROFILE's raters: ratings_from_counts names them slot_1, slot_2, slot_3,
# and a result's rater profile must name the same raters as its agreement
# profile
_PROFILE_RATERS = _raters(3, names=tuple(_PROFILE.rater_marginals))


# The fields every point estimate carries that most tests here are not
# about. The parts and kappa_max say they were left out; the agreement and
# rater profiles are small real ones. Tests about these fields build their
# own.
# The weight matrix every weighted test result records (3 categories)
_LINEAR = [[1.0, 0.5, 0.0], [0.5, 1.0, 0.5], [0.0, 0.5, 1.0]]

_NOT_UNDER_TEST = dict(
    parts=NotComputed(reason="not under test"),
    kappa_max=NotComputed(reason="not under test"),
    agreement_profile=_PROFILE,
    rater_profile=_PROFILE_RATERS,
)


def _fields(point: float, pe: float, weighted: bool = False) -> dict:
    """
    The three fields at ``point`` for a coefficient with chance term ``pe``.

    Po is whatever makes ``point`` with ``pe``; kappa_max is NotComputed,
    as for every coefficient whose chance term puts no limit below 1.
    """
    return dict(
        parts=AgreementParts(
            observed=point * (1 - pe) + pe, chance=pe,
            kind="agreement", weighted=weighted,
        ),
        kappa_max=NotComputed(reason="no limit below 1"),
        agreement_profile=_PROFILE,
        rater_profile=_PROFILE_RATERS,
    )


def _pooled(point: float, weighted: bool = False) -> dict:
    """Fleiss' kappa or Scott's pi: Pe is the sum of squared shares in _PROFILE."""
    pe = sum(p * p for p in _PROFILE.prevalence.values())
    return _fields(point, pe, weighted)


def _gwet(point: float) -> dict:
    """Gwet's AC1, unweighted: Pe is Sum p_j (1 - p_j) / (K - 1) over the shares in _PROFILE."""
    shares = list(_PROFILE.prevalence.values())
    pe = sum(p * (1 - p) for p in shares) / (len(shares) - 1)
    return _fields(point, pe)


def _uniform(point: float, weighted: bool = False) -> dict:
    """Brennan-Prediger: Pe is 1/K for the K categories in _PROFILE; sum(W)/K^2 weighted."""
    n_categories = len(_PROFILE.category_names)
    if weighted:
        return _fields(point, float(np.sum(_LINEAR)) / n_categories**2, weighted)
    return _fields(point, 1 / n_categories, weighted)


def _rater_profile(index) -> AgreementProfile:
    """An agreement profile from ratings, so it carries each rater's marginals."""
    index = np.array(index, dtype=np.int8)
    semantics = RatingsSemantics(
        raters=index.shape[1], categories=UnorderedCategories(("a", "b", "c")),
    )
    return AgreementProfile.build_from_ratings(clean_ratings(category_index=index, semantics=semantics))


# Two raters with identical marginals (1/4, 1/2, 1/4), so Cohen's ceiling is 1
_PAIR = _rater_profile([[0, 0], [1, 1], [2, 1], [1, 2]])
# Three raters, the BALANCED_NIJ subjects with rater identity
_PANEL = _rater_profile([[0, 0, 1], [1, 1, 1], [2, 1, 2], [0, 0, 0]])

# _PANEL's raters, by name; results refer to them by position
_PANEL_RATER_NAMES = tuple(_PANEL.rater_marginals)

# As _NOT_UNDER_TEST, for the individual-marginal results, which need each
# rater's marginals and the raters themselves: three raters
_PANEL_NOT_UNDER_TEST = dict(_NOT_UNDER_TEST, agreement_profile=_PANEL, rater_profile=_raters(3))


def _marginals(profile: AgreementProfile) -> np.ndarray:
    return np.array([list(r.values()) for r in profile.rater_marginals.values()])


def _cohen(point: float, weighted: bool = False) -> dict:
    """Cohen's kappa for _PAIR: Pe = Sum p_a p_b, and kappa_max = 1."""
    p_a, p_b = _marginals(_PAIR)
    pe = p_a @ np.asarray(_LINEAR) @ p_b if weighted else (p_a * p_b).sum()
    fields = _fields(point, float(pe), weighted)
    return dict(fields, kappa_max=1.0, agreement_profile=_PAIR, rater_profile=_raters(2))


def _conger(point: float) -> dict:
    """Conger's kappa for _PANEL: Conger's Pe on its marginals, no kappa_max."""
    m = _marginals(_PANEL)
    pe = (m.mean(axis=0) ** 2).sum() - m.var(axis=0, ddof=1).sum() / 3
    return dict(_fields(point, float(pe)), agreement_profile=_PANEL, rater_profile=_raters(3))


def _light(point: float) -> dict:
    """Light's kappa for _PANEL: every pair's kappa is ``point``, ceiling 1.

    Pairs are keyed by position in the rater profile, (0, 1), (0, 2), (1, 2).
    """
    pairs = list(itertools.combinations(range(3), 2))
    pair = _fields(point, 0.5)["parts"]
    return dict(
        parts=NotComputed(reason="a mean of pairs"),
        kappa_max=NotComputed(reason="an upper bound only"),
        agreement_profile=_PANEL,
        rater_profile=_raters(3),
        pair_parts={p: pair for p in pairs},
        pair_kappa_max={p: 1.0 for p in pairs},
    )


def _alpha(point: float, weighted: bool = False) -> dict:
    """Krippendorff's alpha: De = 0.5, and Do whatever makes ``point``."""
    return dict(
        parts=AgreementParts(
            observed=(1 - point) * 0.5, chance=0.5,
            kind="disagreement", weighted=weighted,
        ),
        kappa_max=NotComputed(reason="no limit below 1"),
        agreement_profile=_PROFILE,
        rater_profile=_PROFILE_RATERS,
    )


def _draws_with_bounds(
    lower: float, upper: float, alpha: float, n_resamples: int, n_failed: int,
) -> np.ndarray:
    """
    Draws whose percentile bounds are ``lower`` and ``upper``: n_failed NaN,
    then the usable ones on a straight line, whose alpha/2 and 1 - alpha/2
    quantiles fall exactly on the two bounds.
    """
    draws = np.full(n_resamples, np.nan)
    n_usable = n_resamples - n_failed
    if n_usable == 1:
        draws[n_failed:] = lower
    elif n_usable > 1:
        q_low, q_high = alpha / 2, 1 - alpha / 2
        span = (upper - lower) / (q_high - q_low)
        draws[n_failed:] = (lower - span * q_low) + span * np.linspace(0, 1, n_usable)
    return draws


def _ci(lower: float = 0.45, upper: float = 0.55, point: float | None = None, **overrides):
    """
    A plain bootstrap interval, for tests that need one but are not about it,
    with draws its bounds follow from.

    Percentile by default. ``method_used="bca"`` gives a BCa interval whose
    z0 is measured against ``point`` (the midpoint if not given), with its
    jackknife estimates not kept; ``method_intended="bca"`` with
    ``method_used="percentile"`` gives BCa's fallback; ``method_used=None``
    an empty interval.
    """
    base = dict(
        lower=lower,
        upper=upper,
        alpha=0.05,
        n_resamples=1000,
        n_failed=0,
        method_intended="percentile",
        method_used="percentile",
    )
    base.update(overrides)
    acceleration = base.pop("acceleration", 0.0)
    base.pop("bias_correction", None)
    base["draws"] = _draws_with_bounds(
        base["lower"], base["upper"], base["alpha"], base["n_resamples"], base["n_failed"],
    )
    if base["method_used"] is None:
        return EmptyBootstrapCIResult(**base)
    if base["method_used"] == "bca":
        point = (base["lower"] + base["upper"]) / 2 if point is None else point
        z0 = BCABootstrapCIResult.compute_bias_correction(base["draws"], point)
        base["lower"], base["upper"] = BCABootstrapCIResult.compute_bounds(
            base["draws"], base["alpha"], z0, acceleration,
        )
        return BCABootstrapCIResult(
            **base, point_estimate=point,
            jackknife_estimates=NotComputed(reason="not under test"),
            acceleration=acceleration, bias_correction=z0,
        )
    return PercentileBootstrapCIResult(**base)


def _ci_from(draws, alpha: float = 0.05):
    """The percentile interval ``percentile_ci`` builds from ``draws``."""
    return percentile_ci(np.asarray(draws, dtype=float), alpha)


def _not_kept(ci):
    """``ci`` with its draws dropped, as keep_draws false leaves it."""
    return dataclasses.replace(ci, draws=NotComputed(reason="draws not kept: keep_draws false"))


def _parametric_ci(lower: float = 0.35, upper: float = 0.45) -> ParametricCIResult:
    """
    A parametric interval, for tests that need an interval with no draws.
    It warns when built (pinned in test_analyzer_classes.py); here it is
    scaffolding, so the warning is suppressed for these lines only.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        return ParametricCIResult(
            lower=lower, upper=upper, alpha=0.05,
            method_intended="parametric_null", method_used="parametric_null",
            variance_source="null",
            variance_reference="Fleiss, Nee & Landis (1979), Eq. 12",
        )


def _interval(method: str, lower: float, upper: float, point: float | None = None):
    """A plain interval of ``method``, the one a result's ci_method names."""
    if method == "parametric_null":
        return _parametric_ci(lower, upper)
    if method == "bca":
        return _ci(lower, upper, point=point, method_intended="bca", method_used="bca")
    return _ci(lower, upper)


def _ci_around(point: float, method: str = "percentile"):
    """An interval 0.05 either side of ``point`` (of 0.5 if it is NaN)."""
    centre = point if math.isfinite(point) else 0.5
    return _interval(method, centre - 0.05, centre + 0.05, point=point)


def _draws_around(point: float, method: str = "percentile") -> np.ndarray | None:
    """Draws that agree with ``_ci_around(point, method)``; None for parametric."""
    ci = _ci_around(point, method)
    return _draws_for(ci) if isinstance(ci, BootstrapCIResult) else None


def _undefined_ci(**overrides) -> BootstrapCIResult:
    """An interval that was attempted and produced nothing: every draw failed."""
    base = dict(
        lower=float("nan"),
        upper=float("nan"),
        alpha=0.05,
        n_resamples=200,
        n_failed=200,
        method_intended="bca",
        method_used=None,
    )
    base.update(overrides)
    return EmptyBootstrapCIResult(**base, draws=np.full(base["n_resamples"], np.nan))


def _draws_for(ci: BootstrapCIResult) -> np.ndarray:
    """The draws ``ci`` holds."""
    return ci.draws


def _pe(point, ci=None) -> PointEstimateResult:
    """A PointEstimateResult whose draws, if any, agree with its interval."""
    draws = _draws_for(ci) if isinstance(ci, BootstrapCIResult) else None
    return PointEstimateResult(point_estimate=point, confidence_interval=ci, balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method=ci.method_intended, **_NOT_UNDER_TEST)


def _matrix_for(weights_type: str) -> list[list[float]] | None:
    """The matrix a result records: None when unweighted, else _LINEAR."""
    return None if weights_type == "identity" else _LINEAR


def _bp() -> BalanceProfile:
    """Balanced profile: 4 subjects, 3 categories, 3 raters each."""
    return BalanceProfile.build_from_ratings(ratings_from_counts(BALANCED_NIJ))


def _unbalanced_bp() -> BalanceProfile:
    """Unbalanced profile: 4 subjects, 2 categories, variable raters."""
    return BalanceProfile.build_from_ratings(ratings_from_counts(UNBALANCED_NIJ))


# -- Pairs and subsets: each one is its coefficient's own result ----------- #
# The per-unit bootstrap always runs (n_resamples >= 2), so every unit that
# was computed has an interval, and its draws unless keep_draws was false.


def _unit(
    point: float,
    coefficient: str = "cohen_kappa",
    ci: BootstrapCIResult | None = None,
    keep_draws: bool = True,
):
    """
    One pair's or subset's result, as the analysis builds it.

    Cohen's units are two raters on _PAIR; Fleiss' and Gwet's sit on the
    small balanced panel. The interval defaults to a plain one, holding its
    draws, or saying they were not kept.
    """
    ci = _ci(0.40, 0.60) if ci is None else ci
    if not keep_draws:
        ci = _not_kept(ci)
    shared = dict(ci_method=ci.method_intended)
    if coefficient == "cohen_kappa":
        return CohenKappaResult(
            point_estimate=point, confidence_interval=ci, balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None,
            **shared, **_cohen(point),
        )
    if coefficient == "fleiss_kappa":
        return FleissKappaResult(
            point_estimate=point, confidence_interval=ci, balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None,
            **shared, **_pooled(point),
        )
    if coefficient == "gwet_ac1":
        return GwetsAC1Result(point_estimate=point, confidence_interval=ci, balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, **shared, **_gwet(point))
    raise ValueError(f"no unit builder for {coefficient}")


def _units(values: dict, coefficient: str = "cohen_kappa", **unit_kwargs) -> dict:
    """One result per unit, keyed like ``values``."""
    return {
        key: _unit(value, coefficient, **unit_kwargs)
        for key, value in values.items()
    }


def _many_units(n_raters: int, k: int) -> dict:
    """Every k-subset of n_raters, each valued 0.5."""
    return {s: 0.5 for s in itertools.combinations(range(n_raters), k)}


# The panel's raters, in position order: pairs and subsets are keyed by
# position, and everything printed names them
RATER_NAMES = ("ann", "bob", "cat")
_RATERS = _raters(names=RATER_NAMES)


# -- Pairwise test data: 3 raters → C(3,2) = 3 pairs ----------------------- #

PAIRS = {(0, 1): 0.6, (0, 2): 0.4, (1, 2): 0.5}
PAIRWISE_MEAN = 0.5  # (0.6 + 0.4 + 0.5) / 3


def _pairwise_kwargs(**overrides):
    """Defaults for PairwisePermutationResult without a bootstrap of the mean."""
    base = dict(
        coefficient_name="cohen_kappa",
        ci_method="percentile",
        balance_profile=_bp(),
        rater_profile=_RATERS,
        weights_type="identity",
        random_state=42, weight_matrix=None,
        pair_results=_units(PAIRS),
        n_pairs=3,
        mean_over_pairs=PAIRWISE_MEAN,
        bootstrap_mean_method=None,
        bootstrap_ci_of_mean=None,
    )
    base.update(overrides)
    return base


def _pairwise_with_bootstrap(**overrides):
    """Defaults for PairwisePermutationResult with correlated bootstrap."""
    return _pairwise_kwargs(**{
        "bootstrap_mean_method": "correlated",
        "bootstrap_ci_of_mean": _ci(0.45, 0.55, n_resamples=3),
        **overrides,
    })


# -- Subset test data: k=2 (same structure as pairs) and k=3 --------------- #

SUBSETS_K2 = {(0, 1): 0.6, (0, 2): 0.4, (1, 2): 0.5}
SUBSET_K2_MEAN = 0.5

SUBSETS_K3 = {(0, 1, 2): 0.55}
SUBSET_K3_MEAN = 0.55


def _subset_kwargs(**overrides):
    """Defaults for SubsetPermutationResult (k=2) without a bootstrap of the mean."""
    base = dict(
        coefficient_name="fleiss_kappa",
        ci_method="percentile",
        balance_profile=_bp(),
        rater_profile=_RATERS,
        weights_type="identity",
        random_state=42, weight_matrix=None,
        subset_results=_units(SUBSETS_K2, "fleiss_kappa"),
        n_subsets=3,
        subset_k=2,
        mean_over_subsets=SUBSET_K2_MEAN,
        bootstrap_mean_method=None,
        bootstrap_ci_of_mean=None,
    )
    base.update(overrides)
    return base


def _subset_k3_kwargs(**overrides):
    """As _subset_kwargs, for k=3: one subset of the three raters."""
    return _subset_kwargs(**{
        "subset_results": _units(SUBSETS_K3, "fleiss_kappa"),
        "n_subsets": 1,
        "subset_k": 3,
        "mean_over_subsets": SUBSET_K3_MEAN,
        **overrides,
    })


def _subset_with_bootstrap(**overrides):
    """Defaults for SubsetPermutationResult (k=2) with correlated bootstrap."""
    return _subset_kwargs(**{
        "bootstrap_mean_method": "correlated",
        "bootstrap_ci_of_mean": _ci(0.45, 0.55, n_resamples=3),
        **overrides,
    })


def _multi_k_kwargs(**overrides):
    """Defaults for MultiKSubsetResult with ks=[2, 3].

    Shares a single balance_profile object across all per-k results
    and the parent (identity check in validation).
    """
    bp = _bp()
    base = dict(
        coefficient_name="fleiss_kappa",
        ci_method="percentile",
        balance_profile=bp,
        rater_profile=_RATERS,
        weights_type="identity",
        random_state=42, weight_matrix=None,
        per_k_results={
            2: SubsetPermutationResult(**_subset_kwargs(balance_profile=bp)),
            3: SubsetPermutationResult(**_subset_k3_kwargs(balance_profile=bp)),
        },
        ks=[2, 3],
    )
    base.update(overrides)
    return base


# ============================================================================ #
#                          PointEstimateResult                                 #
# ============================================================================ #


class TestPointEstimateResultConstruction:
    """Valid construction with various combinations of optional fields."""

    def test_interval_required(self):
        """The analyzers always compute an interval, so None is refused."""
        with pytest.raises(TypeError, match="confidence_interval must be a CIResult, got NoneType"):
            PointEstimateResult(
                point_estimate=0.75,
                confidence_interval=None,

                balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile",
                **_NOT_UNDER_TEST,
            )

    def test_balance_profile_required(self):
        """Every result carries the balance profile of its data."""
        with pytest.raises(ValueError, match="balance_profile must not be None"):
            PointEstimateResult(
                point_estimate=0.75,
                confidence_interval=_ci_around(0.75),

                balance_profile=None, weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile",
                **_NOT_UNDER_TEST,
            )

    def test_with_ci(self):
        """Point estimate with a bootstrap interval and its draws."""
        ci = _ci(0.3, 0.7)
        r = PointEstimateResult(
            point_estimate=0.5,
            confidence_interval=ci,

            balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile",
            **_NOT_UNDER_TEST,
        )
        assert r.confidence_interval is ci
        assert r.confidence_interval.as_tuple() == (0.3, 0.7)

    def test_with_bootstrap(self):
        """Point estimate with bootstrap distribution and its interval."""
        boot = np.array([0.4, 0.5, 0.6])
        r = PointEstimateResult(
            point_estimate=0.5,
            confidence_interval=_ci_from(boot),
            balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile",
            **_NOT_UNDER_TEST,
        )
        np.testing.assert_array_equal(r.confidence_interval.draws, boot)

    def test_with_balance_profile(self):
        """Point estimate with balance profile."""
        bp = _bp()
        r = PointEstimateResult(
            point_estimate=0.5,
            confidence_interval=_ci_around(0.5),

            balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile",
            **_NOT_UNDER_TEST,
        )
        assert r.balance_profile is bp

    def test_all_fields(self):
        """All optional fields populated."""
        bp = _bp()
        r = PointEstimateResult(
            point_estimate=0.5,
            confidence_interval=_ci(0.3, 0.7, n_resamples=5),
            balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile",
            **_NOT_UNDER_TEST,
        )
        assert r.point_estimate == 0.5
        assert r.confidence_interval.as_tuple() == (0.3, 0.7)
        assert len(r.confidence_interval.draws) == 5
        assert r.balance_profile is bp

    def test_with_parametric_ci(self):
        """Any CIResult is accepted, not only a bootstrap one."""
        # The null-variance warning is the interval's own business, and it is
        # pinned in test_analyzer_classes.py. Here the interval is scaffolding,
        # so the filter is suppressed for these three lines only --
        # catch_warnings restores the previous filters on exit.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            ci = ParametricCIResult(
                lower=0.401, upper=0.639, alpha=0.05, method_intended="parametric_null", method_used="parametric_null", variance_source="null", variance_reference="Fleiss, Nee & Landis (1979), Eq. 12",
            )
        r = FleissKappaResult(point_estimate=0.52, confidence_interval=ci, balance_profile=_bp(), weights_type="identity", random_state=None, weight_matrix=None, ci_method="parametric_null", **_pooled(0.52))
        assert r.confidence_interval is ci
        # No random numbers were used, which results in no seed
        assert r.summary()["random_state"] is None

    def test_with_undefined_ci(self):
        """An interval that produced no bounds is still an interval."""
        r = _pe(0.5, _undefined_ci())
        assert r.confidence_interval.is_defined is False
        assert r.point_outside_interval is False

    def test_interval_method_must_match_ci_method(self):
        """A result that says bca cannot hold an interval asked for as percentile."""
        with pytest.raises(ValueError, match="ci_method is 'bca' but confidence_interval was asked for with 'percentile'"):
            FleissKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6),
                balance_profile=_bp(), ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
                **_pooled(0.6),
            )

    def test_is_panel_result(self):
        """PointEstimateResult is a subclass of PanelResult."""
        r = PointEstimateResult(point_estimate=0.5, confidence_interval=_ci_around(0.5), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)
        assert isinstance(r, PanelResult)

    def test_is_frozen(self):
        """Frozen dataclass: cannot reassign attributes."""
        r = PointEstimateResult(point_estimate=0.5, confidence_interval=_ci_around(0.5), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)
        with pytest.raises(AttributeError):
            r.point_estimate = 0.9

    def test_int_point_accepted(self):
        """Integer point values are accepted (int is numeric)."""
        r = PointEstimateResult(point_estimate=1, confidence_interval=_ci_around(1), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)
        assert r.point_estimate == 1


class TestPointEstimateResultValidationRejects:
    """Each constraint in __post_init__ tested with one failing input."""

    def test_point_not_numeric(self):
        """Point must be int or float, not str."""
        with pytest.raises(TypeError, match="point_estimate must be float"):
            PointEstimateResult(point_estimate="0.5", confidence_interval=_ci(), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)

    def test_point_bool_rejected(self):
        """True is an int to Python, but it is not a coefficient value."""
        with pytest.raises(TypeError, match="point_estimate must be float, got bool"):
            PointEstimateResult(point_estimate=True, confidence_interval=_ci(), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)

    @pytest.mark.parametrize("seed", [True, "42", 42.0])
    def test_random_state_must_be_int_or_none(self, seed):
        """The seed is printed and compared, so it must be a plain integer."""
        with pytest.raises(TypeError, match="random_state must be int or None"):
            PointEstimateResult(point_estimate=0.5, confidence_interval=_ci(), balance_profile=_bp(), weights_type="identity", random_state=seed, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)

    def test_bootstrap_interval_needs_a_seed(self):
        """A bootstrap interval was drawn with a seed, so None is refused."""
        with pytest.raises(ValueError, match="must be the seed the bootstrap was drawn with"):
            PointEstimateResult(point_estimate=0.5, confidence_interval=_ci(), balance_profile=_bp(), weights_type="identity", random_state=None, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)

    def test_parametric_interval_refuses_a_seed(self):
        """A parametric interval uses no random numbers, so a seed is refused."""
        with pytest.raises(ValueError, match="must be None for a parametric interval"):
            FleissKappaResult(point_estimate=0.6, confidence_interval=_ci_around(0.6, "parametric_null"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="parametric_null", **_pooled(0.6))

    def test_ci_tuple_rejected(self):
        """A bare pair of floats is no longer an interval."""
        with pytest.raises(TypeError, match="confidence_interval must be"):
            PointEstimateResult(point_estimate=0.5, confidence_interval=(0.3, 0.7), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)

    def test_ci_list_rejected(self):
        with pytest.raises(TypeError, match="confidence_interval must be"):
            PointEstimateResult(point_estimate=0.5, confidence_interval=[0.3, 0.7], balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)

    # Bounds ordering, bounds types and interval length are no longer checked
    # here. An interval validates those when it is built, so a result that
    # re-checked them would be asserting something already guaranteed, in a
    # second place that could drift from the first. See the CIResult tests.

    def test_balance_profile_wrong_type(self):
        """Balance profile must be BalanceProfile, not dict."""
        with pytest.raises(TypeError, match="balance_profile must be"):
            PointEstimateResult(point_estimate=0.5, confidence_interval=_ci_around(0.5), balance_profile={"n_raters": 3}, weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)

    def test_error_prefix(self):
        """Error messages start with [PointEstimateResult] Error."""
        with pytest.raises(TypeError, match=r"\[PointEstimateResult\] Error"):
            PointEstimateResult(point_estimate="bad", confidence_interval=_ci(), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)


class TestPointEstimateResultPointOutsideInterval:
    """
    A point estimate outside its own interval is allowed, and is never silent.

    It used to raise. Strong bias correction puts a BCa interval entirely to
    one side of the point legitimately, so refusing to exist was the wrong
    response -- but it is also the signature of a degenerate bootstrap, and of
    a bootstrap that resampled a different pool than the point estimate was
    computed from. So it is permitted, and the result says so itself, three
    ways. It raises no warning: a run with many pairs would print one per
    pair.
    """

    def test_point_below_interval_is_allowed(self):
        r = _pe(0.2, _ci(0.3, 0.7))
        assert r.point_estimate == 0.2
        assert r.point_outside_interval is True

    def test_point_above_interval_is_allowed(self):
        assert _pe(0.8, _ci(0.3, 0.7)).point_outside_interval is True

    def test_no_warning_raised(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            r = _pe(0.2, _ci(0.3, 0.7))
        assert r.point_outside_interval is True

    def test_point_inside_is_not_outside(self):
        assert _pe(0.5, _ci(0.3, 0.7)).point_outside_interval is False

    def test_boundary_counts_as_inside(self):
        """A point exactly on a bound is in, not out."""
        assert _pe(0.3, _ci(0.3, 0.7)).point_outside_interval is False
        assert _pe(0.7, _ci(0.3, 0.7)).point_outside_interval is False

    def test_undefined_interval_is_not_outside(self):
        """No bounds means no comparison to make -- not a violation."""
        assert _pe(0.5, _undefined_ci()).point_outside_interval is False

    def test_no_interval_is_not_outside(self):
        assert (
            PointEstimateResult(point_estimate=0.5, confidence_interval=_ci_around(0.5), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST).point_outside_interval
            is False
        )

    def test_marker_appears_in_str(self):
        """Visible to anyone who prints the result."""
        assert "POINT OUTSIDE INTERVAL" in str(_pe(0.2, _ci(0.3, 0.7)))

    def test_flag_appears_in_summary(self):
        """Visible to anyone who serializes it."""
        assert _pe(0.2, _ci(0.3, 0.7)).summary()["point_outside_interval"] is True


class TestPointEstimateResultStr:
    """The compact display string under different field combinations."""

    def test_point_and_interval(self):
        """The point and its interval; the base class has no name to print."""
        s = str(PointEstimateResult(point_estimate=0.523, confidence_interval=_ci_around(0.523), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST))
        assert s == "= 0.523 [0.473, 0.573] (95% CI, method: percentile, n=1000)\n  seed 42"

    def test_with_ci(self):
        """Point + CI. The interval renders itself."""
        s = str(_pe(0.523, _ci(0.481, 0.565)))
        assert s == "= 0.523 [0.481, 0.565] (95% CI, method: percentile, n=1000)\n  seed 42"

    def test_ci_qualifiers_travel_with_the_interval(self):
        """A fallback and a failure count appear without this class's help."""
        fallen = _ci(
            0.481, 0.565,
            method_intended="bca", method_used="percentile", n_failed=12,
        )
        s = str(_pe(0.523, fallen))
        assert "percentile [bca requested]" in s
        assert "12 failed" in s

    def test_with_ci_and_bootstrap(self):
        """The bootstrap count is dropped once an interval says n= itself."""
        boot = np.ones(1000)
        s = str(PointEstimateResult(point_estimate=1.0, confidence_interval=_ci(1.0, 1.0), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST))
        assert "n=1000" in s
        assert "n_bootstrap" not in s

    def test_undefined_ci_says_so(self):
        s = str(_pe(0.5, _undefined_ci()))
        assert "[undefined]" in s
        assert "method: none" in s


class TestPointEstimateResultRaterProfile:
    """The raters are required, and the two profiles must agree."""

    def test_missing_raters_refused(self):
        for missing in (None, NotComputed(reason="no raters")):
            with pytest.raises(TypeError, match="rater_profile must be RaterProfile, got"):
                PointEstimateResult(
                    point_estimate=0.5, confidence_interval=_ci_around(0.5), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **dict(_NOT_UNDER_TEST, rater_profile=missing),
                )

    def test_both_profiles_describe_the_same_subjects(self):
        with pytest.raises(ValueError, match="rater_profile has 5 subjects but balance_profile has 4"):
            PointEstimateResult(
                point_estimate=0.5, confidence_interval=_ci_around(0.5), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **dict(_NOT_UNDER_TEST, rater_profile=_raters(3, n_subjects=5)),
            )

    def test_summary_names_the_raters(self):
        r = PointEstimateResult(point_estimate=0.5, confidence_interval=_ci_around(0.5), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)
        assert r.summary()["raters"]["rater_names"] == ["slot_1", "slot_2", "slot_3"]

    def test_agreement_profile_names_other_raters_refused(self):
        """rater_profile holds the names; the agreement profile's copy must match."""
        fields = dict(_NOT_UNDER_TEST, rater_profile=_raters(3, names=("ann", "bob", "cat")))
        with pytest.raises(ValueError, match="the agreement profile's raters are"):
            PointEstimateResult(point_estimate=0.5, confidence_interval=_ci_around(0.5), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **fields)

    def test_agreement_profile_raters_in_another_order_refused(self):
        """Same names, another order: positions would point at the wrong raters."""
        reordered = _raters(3, names=("slot_2", "slot_1", "slot_3"))
        with pytest.raises(ValueError, match="in the same order"):
            PointEstimateResult(point_estimate=0.5, confidence_interval=_ci_around(0.5), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **dict(_NOT_UNDER_TEST, rater_profile=reordered))



class TestPointEstimateResultEquality:
    """
    Two results built apart compare equal. Their balance and rater profiles
    hold arrays, which used to make == raise or compare by identity.
    """

    @staticmethod
    def _result(point=0.5):
        raters = _raters(3, names=tuple(_PROFILE.rater_marginals))
        return PointEstimateResult(point_estimate=point, confidence_interval=_ci_around(point), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **dict(_NOT_UNDER_TEST, rater_profile=raters))

    def test_equal_results_compare_equal(self):
        assert self._result() == self._result()

    def test_different_results_compare_unequal(self):
        assert self._result(0.5) != self._result(0.6)
class TestPointEstimateResultSummary:
    """The plain-types dict under different field combinations."""

    def test_point_only(self):
        """Minimal summary: the point, its interval and the required fields."""
        d = PointEstimateResult(point_estimate=0.75, confidence_interval=_ci_around(0.75), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST).summary()
        assert set(d) == {
            "_package_version",
            "point_estimate", "ci", "ci_lower", "ci_upper", "point_outside_interval",
            "bootstrap_draws_mean", "bootstrap_se",
            "ci_method", "weights_type", "weight_matrix", "random_state",
            "balance", "raters", "chance_model", "parts", "kappa_max", "agreement_profile",
        }
        assert d["point_estimate"] == 0.75
        assert d["random_state"] == 42

    def test_with_ci(self):
        """CI adds the interval's own summary plus hoisted bounds."""
        d = _pe(0.5, _ci(0.3, 0.7)).summary()
        assert d["point_estimate"] == 0.5
        assert d["ci_lower"] == 0.3
        assert d["ci_upper"] == 0.7
        assert d["point_outside_interval"] is False
        assert d["ci"]["method_used"] == "percentile"
        assert d["ci"]["n_failed"] == 0

    def test_with_bootstrap(self):
        """Draws add their mean and standard error; counts live in 'ci'."""
        boot = np.array([1.0, 2.0, 3.0])
        d = PointEstimateResult(
            point_estimate=2.0, confidence_interval=_ci_from(boot), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile",
            **_NOT_UNDER_TEST,
        ).summary()
        assert abs(d["bootstrap_draws_mean"] - 2.0) < 1e-12
        assert abs(d["bootstrap_se"] - 1.0) < 1e-12
        assert d["ci"]["n_resamples"] == 3
        assert "bootstrap_n" not in d

    def test_with_balance_profile(self):
        """Balance profile adds nested 'balance' dict."""
        bp = _bp()
        d = PointEstimateResult(point_estimate=0.5, confidence_interval=_ci_around(0.5), balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST).summary()
        assert "balance" in d
        assert isinstance(d["balance"], dict)

    def test_all_fields(self):
        """Full summary has all keys."""
        boot = np.array([0.4, 0.5, 0.6])
        bp = _bp()
        d = PointEstimateResult(
            point_estimate=0.5, confidence_interval=_ci(0.4, 0.6, n_resamples=3), balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile",
            **_NOT_UNDER_TEST,
        ).summary()
        expected_keys = {
            "_package_version",
            "point_estimate", "ci", "ci_lower", "ci_upper", "point_outside_interval",
            "bootstrap_draws_mean", "bootstrap_se",
            "ci_method", "weights_type", "weight_matrix", "random_state",
            "balance", "raters", "chance_model", "parts", "kappa_max", "agreement_profile",
        }
        assert set(d.keys()) == expected_keys


class TestPointEstimateResultParts:
    """What the coefficient is made of, checked against the point estimate."""

    def _result(self, point, **overrides):
        kwargs = dict(_NOT_UNDER_TEST, **overrides)
        return PointEstimateResult(point_estimate=point, confidence_interval=_ci_around(point), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **kwargs)

    def test_parts_that_rebuild_the_point_accepted(self):
        parts = AgreementParts(observed=0.8, chance=0.5, kind="agreement", weighted=False)
        assert self._result(0.6, parts=parts).parts is parts

    def test_parts_that_do_not_rebuild_the_point_refused(self):
        parts = AgreementParts(observed=0.8, chance=0.5, kind="agreement", weighted=False)
        with pytest.raises(ValueError, match="make 0.600000, but the point estimate is 0.610000"):
            self._result(0.61, parts=parts)

    def test_disagreement_parts(self):
        """Krippendorff: 1 - Do / De."""
        parts = AgreementParts(observed=0.2, chance=0.5, kind="disagreement", weighted=False)
        assert self._result(0.6, parts=parts).parts is parts

    def test_nan_point_needs_parts_that_make_nan(self):
        undefined = AgreementParts(observed=1.0, chance=1.0, kind="agreement", weighted=False)
        assert self._result(float("nan"), parts=undefined).parts is undefined
        with pytest.raises(ValueError, match="parts"):
            self._result(0.0, parts=undefined)

    def test_parts_none_refused(self):
        """None cannot say why; NotComputed must."""
        with pytest.raises(TypeError, match="parts must be AgreementParts or NotComputed"):
            self._result(0.6, parts=None)

    def test_kappa_max_bounds_the_point(self):
        assert self._result(0.6, kappa_max=0.6).kappa_max == 0.6
        with pytest.raises(ValueError, match="exceeds kappa_max"):
            self._result(0.61, kappa_max=0.6)

    def test_kappa_max_above_one_refused(self):
        with pytest.raises(ValueError, match=r"kappa_max must be in \[0, 1\]"):
            self._result(0.6, kappa_max=1.2)

    def test_negative_kappa_max_refused(self):
        """Independent ratings are always possible, so the maximum is at least 0."""
        with pytest.raises(ValueError, match=r"kappa_max must be in \[0, 1\]"):
            self._result(-0.2, kappa_max=-0.1)

    def test_kappa_max_none_refused(self):
        with pytest.raises(TypeError, match="kappa_max must be a number or NotComputed"):
            self._result(0.6, kappa_max=None)

    def test_agreement_profile_required(self):
        with pytest.raises(TypeError, match="agreement_profile must be AgreementProfile"):
            self._result(0.6, agreement_profile=None)

    def test_summary_plain_types(self):
        parts = AgreementParts(observed=0.8, chance=0.5, kind="agreement", weighted=False)
        d = self._result(0.6, parts=parts, kappa_max=0.75).summary()
        assert d["parts"] == parts.summary()
        assert d["kappa_max"] == 0.75
        assert d["agreement_profile"]["n_subjects"] == 4

    def test_summary_says_why_not(self):
        d = self._result(0.6).summary()
        assert d["parts"] == {"not_computed": "not under test"}
        assert d["kappa_max"] == {"not_computed": "not under test"}


class TestPointEstimateResultBCaPoint:
    """
    The interval checks its draws itself. What only I can check: a BCa
    interval measured its bias correction against my point.
    """

    def test_bca_interval_at_my_point_accepted(self):
        r = FleissKappaResult(point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_pooled(0.6))
        assert r.confidence_interval.point_estimate == 0.6

    def test_bca_interval_at_another_point_refused(self):
        with pytest.raises(ValueError, match="the BCa interval was computed at point estimate 0.5, but my point estimate is 0.6"):
            FleissKappaResult(point_estimate=0.6, confidence_interval=_ci(0.55, 0.65, point=0.5, method_intended="bca", method_used="bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_pooled(0.6))

    def test_error_prefix(self):
        with pytest.raises(ValueError, match=r"\[FleissKappaResult\] Error"):
            FleissKappaResult(point_estimate=0.6, confidence_interval=_ci(0.55, 0.65, point=0.5, method_intended="bca", method_used="bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_pooled(0.6))


class TestPointEstimateResultDrawsNotKept:
    """
    A bootstrap whose draws were not kept (keep_draws: false in a permutation
    analysis) holds NotComputed in their place on its interval, saying why.
    """

    def test_bootstrap_interval_with_draws_not_kept(self):
        r = PointEstimateResult(point_estimate=0.5, confidence_interval=_not_kept(_ci(0.3, 0.7)), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)
        assert r.confidence_interval.draws.reason == "draws not kept: keep_draws false"

    def test_summary_says_why(self):
        d = PointEstimateResult(point_estimate=0.5, confidence_interval=_not_kept(_ci(0.3, 0.7)), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST).summary()
        assert d["bootstrap_draws_mean"] == {"not_computed": "draws not kept: keep_draws false"}
        assert d["bootstrap_se"] == {"not_computed": "draws not kept: keep_draws false"}

    def test_plot_says_why(self):
        from interrater.visualizers import plot_bootstrap_distribution

        r = PointEstimateResult(point_estimate=0.5, confidence_interval=_not_kept(_ci(0.3, 0.7)), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST)
        with pytest.raises(ValueError, match="draws were not kept"):
            plot_bootstrap_distribution(r)


class TestPointEstimateResultDrawMoments:
    """bootstrap_draws_mean and bootstrap_se use the usable draws only."""

    def test_nan_draws_do_not_poison_the_summary(self):
        """One NaN draw used to make both numbers NaN."""
        draws = np.array([np.nan, 1.0, 2.0, 3.0])
        ci = _ci_from(draws)
        d = PointEstimateResult(point_estimate=2.0, confidence_interval=ci, balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST).summary()
        assert d["bootstrap_draws_mean"] == 2.0
        assert d["bootstrap_se"] == 1.0

    def test_se_divides_by_n_minus_1(self):
        """Efron & Tibshirani (1986) eq. 2.4."""
        draws = np.array([0.0, 1.0])
        d = PointEstimateResult(
            point_estimate=0.5, confidence_interval=_ci_from(draws), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile",
            **_NOT_UNDER_TEST,
        ).summary()
        assert abs(d["bootstrap_se"] - np.sqrt(0.5)) < 1e-12

    def test_every_draw_failed_gives_none(self):
        d = PointEstimateResult(
            point_estimate=0.5, confidence_interval=_undefined_ci(), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca",
            **_NOT_UNDER_TEST,
        ).summary()
        assert d["bootstrap_draws_mean"] is None
        assert d["bootstrap_se"] is None

    def test_one_usable_draw_has_a_mean_but_no_se(self):
        draws = np.array([np.nan, 0.5])
        ci = _ci(0.5, 0.5, n_resamples=2, n_failed=1)
        d = PointEstimateResult(point_estimate=0.5, confidence_interval=ci, balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_NOT_UNDER_TEST).summary()
        assert d["bootstrap_draws_mean"] == 0.5
        assert d["bootstrap_se"] is None


# ============================================================================ #
#                         HypothesisTestResult                                 #
# ============================================================================ #

_NULL_REFERENCE = "Fleiss, Nee & Landis (1979), Eq. 12"


def _permutation_test(**overrides) -> HypothesisTestResult:
    """
    A valid permutation test, every field passed.

    Hand-worked counts: 10 permutations, one undefined (NaN), so 9 usable;
    2 at or above the observed 0.2, 7 at or below. With the observed data
    counted as one more arrangement (Phipson & Smyth 2010): greater = 3/10,
    less = 8/10, two-sided = 2 * 3/10 = 0.6.
    """
    kwargs = dict(
        coefficient_name="fleiss_kappa", weights_type="identity", weight_matrix=None,
        point_estimate=0.2, method="permutation", alternative="two-sided",
        p_value=0.6, alpha=0.05, reject_null=False,
        z_statistic=None, null_variance=None, null_variance_reference=None,
        null_distribution=np.array(
            [-0.3, -0.2, -0.1, 0.0, 0.05, 0.1, 0.15, 0.25, 0.3, np.nan]
        ),
        n_resamples=10, scheme="within_rater_shuffle", random_state=42,
        n_usable=9, n_at_or_above=2, n_at_or_below=7,
    )
    kwargs.update(overrides)
    return HypothesisTestResult(**kwargs)


def _parametric_test(**overrides) -> HypothesisTestResult:
    """A valid parametric-null test, every field passed."""
    kwargs = dict(
        coefficient_name="fleiss_kappa", weights_type="identity", weight_matrix=None,
        point_estimate=0.65, method="parametric_null", alternative="two-sided",
        p_value=0.0006, alpha=0.05, reject_null=True,
        z_statistic=3.42, null_variance=0.036, null_variance_reference=_NULL_REFERENCE,
        null_distribution=None, n_resamples=None, scheme=None, random_state=None,
        n_usable=None, n_at_or_above=None, n_at_or_below=None,
    )
    kwargs.update(overrides)
    return HypothesisTestResult(**kwargs)


_PARAMETRIC_ONLY = ("z_statistic", "null_variance", "null_variance_reference")
_PERMUTATION_ONLY = (
    "null_distribution", "n_resamples", "scheme", "random_state",
    "n_usable", "n_at_or_above", "n_at_or_below",
)


class TestHypothesisTestResultConstruction:
    """Valid construction, keyword-only, with every field passed."""

    def test_parametric_null(self):
        r = _parametric_test()
        assert (r.p_value, r.reject_null, r.z_statistic, r.null_variance) == (0.0006, True, 3.42, 0.036)
        assert all(getattr(r, name) is None for name in _PERMUTATION_ONLY)

    def test_permutation(self):
        r = _permutation_test()
        assert (r.method, r.n_resamples, r.n_usable) == ("permutation", 10, 9)
        assert all(getattr(r, name) is None for name in _PARAMETRIC_ONLY)

    def test_is_frozen(self):
        with pytest.raises(AttributeError):
            _parametric_test().p_value = 0.01

    def test_positional_arguments_refused(self):
        """kw_only: a swapped p-value and alpha cannot pass unseen."""
        with pytest.raises(TypeError):
            HypothesisTestResult(0.03, 0.05, True, "permutation", 0.41, "fleiss_kappa")

    def test_every_field_must_be_passed(self):
        """No defaults: a field left out is an error, even one that would be None."""
        kwargs = dict(
            coefficient_name="fleiss_kappa", weights_type="identity", weight_matrix=None,
            point_estimate=0.65, method="parametric_null", alternative="two-sided",
            p_value=0.0006, alpha=0.05, reject_null=True,
            z_statistic=3.42, null_variance=0.036, null_variance_reference=_NULL_REFERENCE,
        )
        with pytest.raises(TypeError, match="missing"):
            HypothesisTestResult(**kwargs)

    def test_boundary_p_equals_alpha_reject(self):
        """At p == alpha, either decision is valid -- reject accepted."""
        assert _parametric_test(p_value=0.05, reject_null=True).reject_null is True

    def test_boundary_p_equals_alpha_no_reject(self):
        """At p == alpha, either decision is valid -- fail to reject accepted."""
        assert _parametric_test(p_value=0.05, reject_null=False).reject_null is False

    def test_equal_tests_compare_equal(self):
        """
        null_distribution is left out of ==: compared with ==, two arrays give
        an array of True/False values, which used to make == raise.
        """
        assert _permutation_test() == _permutation_test()
        assert _permutation_test() != _permutation_test(random_state=7)

    def test_repr_leaves_out_the_null_distribution(self):
        assert "null_distribution" not in repr(_permutation_test())


class TestHypothesisTestResultValidation:
    """__post_init__ validation with TypeError/ValueError separation."""

    # --- p_value ------------------------------------------------------------ #

    def test_p_value_not_numeric(self):
        with pytest.raises(TypeError, match="p_value must be float"):
            _parametric_test(p_value="0.5")

    def test_p_value_negative(self):
        with pytest.raises(ValueError, match=r"p_value must be in \[0, 1\]"):
            _parametric_test(p_value=-0.1)

    def test_p_value_above_one(self):
        with pytest.raises(ValueError, match=r"p_value must be in \[0, 1\]"):
            _parametric_test(p_value=1.5)

    # --- alpha -------------------------------------------------------------- #

    def test_alpha_not_numeric(self):
        with pytest.raises(TypeError, match="alpha must be float"):
            _parametric_test(alpha="0.05")

    def test_alpha_zero(self):
        with pytest.raises(ValueError, match=r"alpha must be in \(0, 1\)"):
            _parametric_test(alpha=0.0)

    def test_alpha_one(self):
        with pytest.raises(ValueError, match=r"alpha must be in \(0, 1\)"):
            _parametric_test(alpha=1.0)

    # --- reject_null -------------------------------------------------------- #

    def test_reject_null_not_bool(self):
        with pytest.raises(TypeError, match="reject_null must be bool"):
            _parametric_test(reject_null=1)

    def test_reject_null_false_but_p_below_alpha(self):
        """p < alpha but reject_null=False is inconsistent."""
        with pytest.raises(ValueError, match="reject_null is False but"):
            _parametric_test(p_value=0.01, reject_null=False)

    def test_reject_null_true_but_p_above_alpha(self):
        """p > alpha but reject_null=True is inconsistent."""
        with pytest.raises(ValueError, match="reject_null is True but"):
            _parametric_test(p_value=0.5, reject_null=True)

    # --- method ------------------------------------------------------------- #

    def test_method_not_str(self):
        with pytest.raises(TypeError, match="method must be str"):
            _parametric_test(method=42)

    def test_method_invalid(self):
        with pytest.raises(ValueError, match="method must be"):
            _parametric_test(method="custom")

    # --- point -------------------------------------------------------------- #

    def test_point_not_numeric(self):
        with pytest.raises(TypeError, match="point_estimate must be float"):
            _parametric_test(point_estimate="0.1")

    def test_point_nan_refused(self):
        """What a permutation test used to return for an undefined coefficient."""
        with pytest.raises(ValueError, match="undefined"):
            _permutation_test(point_estimate=float("nan"))

    # --- alternative -------------------------------------------------------- #

    @pytest.mark.parametrize("build", [_permutation_test, _parametric_test])
    @pytest.mark.parametrize("alternative", [None, "sideways"])
    def test_alternative_required_and_known(self, build, alternative):
        """Both methods' p-values depend on the alternative."""
        with pytest.raises(ValueError, match="alternative must be"):
            build(alternative=alternative)

    # --- Each method fills its own fields and only those -------------------- #

    @pytest.mark.parametrize("name", _PERMUTATION_ONLY)
    def test_permutation_needs_its_fields(self, name):
        with pytest.raises(ValueError, match=f"{name} must be given for method='permutation'"):
            _permutation_test(**{name: None})

    @pytest.mark.parametrize("name", _PARAMETRIC_ONLY)
    def test_parametric_needs_its_fields(self, name):
        with pytest.raises(ValueError, match=f"{name} must be given for method='parametric_null'"):
            _parametric_test(**{name: None})

    @pytest.mark.parametrize("name, value", [
        ("z_statistic", 3.42), ("null_variance", 0.036),
        ("null_variance_reference", _NULL_REFERENCE),
    ])
    def test_permutation_refuses_parametric_fields(self, name, value):
        with pytest.raises(ValueError, match=f"{name} must be None for method='permutation'"):
            _permutation_test(**{name: value})

    @pytest.mark.parametrize("name, value", [
        ("scheme", "within_rater_shuffle"), ("random_state", 42), ("n_resamples", 10),
    ])
    def test_parametric_refuses_permutation_fields(self, name, value):
        with pytest.raises(ValueError, match=f"{name} must be None for method='parametric_null'"):
            _parametric_test(**{name: value})

    # --- Values of the fields that are set ---------------------------------- #

    def test_z_statistic_not_numeric(self):
        with pytest.raises(TypeError, match="z_statistic must be float"):
            _parametric_test(z_statistic="3.42")

    def test_null_variance_not_numeric(self):
        with pytest.raises(TypeError, match="null_variance must be float"):
            _parametric_test(null_variance="0.036")

    def test_null_variance_negative(self):
        with pytest.raises(ValueError, match="null_variance must be >= 0"):
            _parametric_test(null_variance=-0.01)

    def test_null_distribution_not_ndarray(self):
        with pytest.raises(TypeError, match="null_distribution must be"):
            _permutation_test(null_distribution=[0.1, 0.2])

    @pytest.mark.parametrize("value", [10.0, True])
    def test_n_permutations_not_int(self, value):
        with pytest.raises(TypeError, match="n_resamples must be int"):
            _permutation_test(n_resamples=value)

    @pytest.mark.parametrize("name", ["p_value", "alpha", "point_estimate", "z_statistic", "null_variance"])
    def test_bool_refused_as_number(self, name):
        """bool is a subclass of int (PEP 285): True would otherwise pass as 1."""
        with pytest.raises(TypeError, match=f"{name} must be float"):
            _parametric_test(**{name: True})

    def test_n_permutations_zero(self):
        with pytest.raises(ValueError, match="n_resamples must be >= 1"):
            _permutation_test(n_resamples=0)

    # --- Error prefix ------------------------------------------------------- #

    def test_error_prefix(self):
        with pytest.raises(TypeError, match=r"\[HypothesisTestResult\] Error"):
            _parametric_test(p_value="bad")


class TestHypothesisTestResultCoefficientAndWeights:
    """Which coefficient was tested, and with which weighting."""

    def test_coefficient_name_unknown_refused(self):
        """Checked against COEFFICIENT_RESULTS, where every result's name lives."""
        with pytest.raises(ValueError, match="coefficient_name must be one of"):
            _permutation_test(coefficient_name="fleiss")

    def test_every_coefficient_accepted(self):
        from interrater.intermediates.results.analyzer_results import COEFFICIENT_RESULTS

        for name in COEFFICIENT_RESULTS:
            assert _permutation_test(coefficient_name=name).coefficient_name == name

    def test_weighted_test_recorded_and_printed(self):
        r = _permutation_test(
            coefficient_name="cohen_kappa", weights_type="quadratic",
            weight_matrix=[[1.0, 0.75], [0.75, 1.0]],
        )
        assert str(r).startswith("H₀: Cohen's κ (quadratic weights) = 0,")
        assert r.summary()["weights_type"] == "quadratic"
        assert r.summary()["weight_matrix"] == [[1.0, 0.75], [0.75, 1.0]]

    def test_unweighted_prints_no_weighting(self):
        assert str(_permutation_test()).startswith("H₀: Fleiss' κ = 0,")

    def test_weights_on_coefficient_without_weighted_form_refused(self):
        with pytest.raises(ValueError, match="no weighted form"):
            _permutation_test(
                coefficient_name="scotts_pi", weights_type="quadratic",
                weight_matrix=[[1.0, 0.75], [0.75, 1.0]],
            )

    def test_matrix_without_weighting_refused(self):
        with pytest.raises(ValueError, match="weight_matrix must be None exactly when"):
            _permutation_test(weight_matrix=[[1.0, 0.0], [0.0, 1.0]])


class TestHypothesisTestResultStr:
    """The two printouts, parametric and permutation."""

    # The shuffles' mean in _permutation_test, NaN left out: 0.25 / 9
    _NULL_MEAN = "0.028"

    @pytest.mark.parametrize("name, printed", [
        ("gwet_ac1", "Gwet's AC1"),
        ("brennan_prediger", "Brennan-Prediger"),
    ])
    def test_not_zero_under_independence_states_the_null(self, name, printed):
        """AC1 and Brennan-Prediger are not 0 for independent raters: the
        line names the null in words and gives the mean of the shuffles."""
        assert str(_permutation_test(coefficient_name=name)).startswith(
            f"H₀: raters rate independently ({printed} null mean "
            f"{self._NULL_MEAN}), two-sided p = 0.600000"
        )

    def test_ac2_keeps_its_weighting(self):
        r = _permutation_test(
            coefficient_name="gwet_ac1", weights_type="quadratic",
            weight_matrix=[[1.0, 0.75], [0.75, 1.0]],
        )
        assert str(r).startswith(
            f"H₀: raters rate independently (Gwet's AC1 (quadratic weights) "
            f"null mean {self._NULL_MEAN}),"
        )

    @pytest.mark.parametrize("name, printed", [
        ("fleiss_kappa", "Fleiss' κ"),
        ("scotts_pi", "Scott's π"),
        ("cohen_kappa", "Cohen's κ"),
        ("conger_kappa", "Conger's κ"),
        ("light_kappa", "Light's κ"),
        ("krippendorff_alpha", "Krippendorff's α"),
    ])
    def test_zero_under_independence_says_equals_zero(self, name, printed):
        """The kappa family and alpha are 0 for independent raters, so the
        line keeps "= 0" and gives no null mean."""
        line = str(_permutation_test(coefficient_name=name))
        assert line.startswith(f"H₀: {printed} = 0, ")
        assert "null mean" not in line

    def test_parametric_format(self):
        assert str(_parametric_test()) == (
            "H₀: Fleiss' κ = 0, z = 3.42, two-sided p = 0.000600 (method: "
            "parametric null, null variance: Fleiss, Nee & Landis (1979), "
            "Eq. 12), reject at α = 0.05"
        )

    def test_permutation_format(self):
        assert str(_permutation_test()) == (
            "H₀: Fleiss' κ = 0, two-sided p = 0.600000 (method: permutation, "
            "9 of 10 permutations usable, within_rater_shuffle, seed 42), fail "
            "to reject at α = 0.05. Two-sided p is twice the smaller one-sided p "
            "(Fisher's rule; Kulinskaya 2008)"
        )

    def test_all_permutations_usable(self):
        """No undefined permutation: just the count."""
        r = _permutation_test(
            null_distribution=np.zeros(9), n_resamples=9, alternative="greater", p_value=0.3,
        )
        assert "(method: permutation, 9 permutations, within_rater_shuffle, seed 42)" in str(r)

    def test_very_small_p_value(self):
        """p < 0.000001 uses 'p < 0.000001' format."""
        assert "two-sided p < 0.000001" in str(_parametric_test(p_value=1e-10))

    def test_one_sided_permutation_has_no_doubling_note(self):
        r = _permutation_test(alternative="greater", p_value=0.3)
        assert "greater p = 0.300000" in str(r)
        assert "Kulinskaya" not in str(r)


class TestHypothesisTestResultSummary:
    """summary() gives every field but null_distribution; the other method's are None."""

    KEYS = {
        "_package_version",
        "coefficient_name", "weights_type", "weight_matrix", "point_estimate", "method",
        "alternative", "p_value", "alpha", "reject_null",
        "z_statistic", "null_variance", "null_variance_reference",
        "n_resamples", "scheme", "random_state",
        "n_usable", "n_at_or_above", "n_at_or_below",
    }

    @pytest.mark.parametrize("build", [_permutation_test, _parametric_test])
    def test_same_keys_for_both_methods(self, build):
        assert set(build().summary()) == self.KEYS

    def test_parametric_values(self):
        d = _parametric_test().summary()
        assert (d["z_statistic"], d["null_variance"]) == (3.42, 0.036)
        assert d["null_variance_reference"] == _NULL_REFERENCE
        assert all(d[name] is None for name in _PERMUTATION_ONLY if name != "null_distribution")

    def test_permutation_values(self):
        d = _permutation_test().summary()
        assert (d["n_resamples"], d["scheme"], d["random_state"]) == (10, "within_rater_shuffle", 42)
        assert (d["n_usable"], d["n_at_or_above"], d["n_at_or_below"]) == (9, 2, 7)
        assert all(d[name] is None for name in _PARAMETRIC_ONLY)


class TestHypothesisTestResultCounts:
    """The permutation p-value follows from the counts the result records."""

    @pytest.mark.parametrize("alternative, expected", [
        ("greater", 0.3), ("less", 0.8), ("two-sided", 0.6),
    ])
    def test_formula(self, alternative, expected):
        assert HypothesisTestResult.compute_permutation_p_value(2, 7, 9, alternative) == pytest.approx(expected)

    def test_two_sided_capped_at_one(self):
        """Both tails at 0.6; twice the smaller would be 1.2."""
        assert HypothesisTestResult.compute_permutation_p_value(5, 5, 9, "two-sided") == 1.0

    def test_never_zero(self):
        """No permutation as extreme as the observed: 1/(B+1), not 0."""
        assert HypothesisTestResult.compute_permutation_p_value(0, 9, 9, "greater") == pytest.approx(0.1)

    def test_consistent_counts_accepted(self):
        assert _permutation_test().n_usable == 9

    def test_p_value_not_following_counts_refused(self):
        with pytest.raises(ValueError, match="does not follow from the counts"):
            _permutation_test(p_value=0.3)

    @pytest.mark.parametrize("overrides, match", [
        (dict(n_usable=11), "cannot exceed n_resamples"),
        (dict(n_usable=0), "n_usable must be >= 1"),
        (dict(n_at_or_above=10), r"n_at_or_above must be in \[0"),
        (dict(n_at_or_below=-1), r"n_at_or_below must be in \[0"),
    ])
    def test_counts_out_of_range_refused(self, overrides, match):
        with pytest.raises(ValueError, match=match):
            _permutation_test(**overrides)

    def test_count_not_int_refused(self):
        with pytest.raises(TypeError, match="n_usable must be int"):
            _permutation_test(n_usable=9.0)


class TestNullVarianceReference:
    """A parametric result names its null variance; a permutation result has none."""

    def test_printed(self):
        assert "(method: parametric null, null variance: Fleiss, Nee & Landis (1979), Eq. 12)" in str(_parametric_test())

    @pytest.mark.parametrize("reference", ["", "   "])
    def test_must_name_a_source(self, reference):
        with pytest.raises(ValueError, match="null_variance_reference must name"):
            _parametric_test(null_variance_reference=reference)

    def test_interval_names_its_variance(self):
        import warnings
        from interrater.intermediates.results.ci_results import ParametricCIResult
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ci = ParametricCIResult(lower=0.4, upper=0.6, alpha=0.05,
                                    method_intended="parametric_null", method_used="parametric_null",
                                    variance_source="null", variance_reference="Fleiss, Nee & Landis (1979), Eq. 12")
            assert "null variance of Fleiss, Nee & Landis (1979), Eq. 12" in str(ci)
            assert ci.summary()["variance_reference"] == "Fleiss, Nee & Landis (1979), Eq. 12"
            with pytest.raises(ValueError, match="variance_reference must name"):
                ParametricCIResult(lower=0.4, upper=0.6, alpha=0.05,
                                   method_intended="parametric_null", method_used="parametric_null",
                                   variance_source="null", variance_reference="")


class TestHypothesisTestResultSchemeAndSeed:
    """scheme and random_state: set on every permutation test, checked."""

    def test_recorded(self):
        r = _permutation_test(scheme="pool_and_redistribute", random_state=7)
        assert (r.scheme, r.random_state) == ("pool_and_redistribute", 7)
        assert "pool_and_redistribute, seed 7)" in str(r)
        d = r.summary()
        assert (d["scheme"], d["random_state"]) == ("pool_and_redistribute", 7)

    def test_unknown_scheme_refused(self):
        with pytest.raises(ValueError, match="scheme must be 'within_rater_shuffle'"):
            _permutation_test(scheme="within_subject")

    def test_bool_seed_refused(self):
        with pytest.raises(TypeError, match="random_state must be int"):
            _permutation_test(random_state=True)


# ============================================================================ #
#                           PermutationResult                                  #
# ============================================================================ #


class TestCoefficientNames:
    """
    Every coefficient's config name, printed name and symbol are declared
    once, on its own result class. Everything that shows a coefficient --
    printed results, permutation tables, hypothesis tests, plots -- reads
    them there, through result_class_for. There used to be four tables and
    three spellings.
    """

    LEAVES = [
        FleissKappaResult, ScottsPiResult, GwetsAC1Result, BrennanPredigerResult,
        KrippendorffAlphaResult, CohenKappaResult, CongerKappaResult, LightKappaResult,
    ]

    @pytest.mark.parametrize("cls", LEAVES, ids=lambda c: c.__name__)
    def test_each_class_declares_its_own(self, cls):
        """Declared on the class itself, not inherited, and not a dataclass field."""
        for attr in ("COEFFICIENT_NAME", "PRINTED_NAME", "SYMBOL", "CHANCE_MODEL"):
            assert vars(cls).get(attr), (cls.__name__, attr)
        assert "_name" not in vars(cls)
        assert {f.name for f in dataclasses.fields(cls)}.isdisjoint(
            {"COEFFICIENT_NAME", "PRINTED_NAME", "SYMBOL", "CHANCE_MODEL"}
        )

    @pytest.mark.parametrize("cls", LEAVES, ids=lambda c: c.__name__)
    def test_chance_model_is_a_known_one(self, cls):
        from interrater.intermediates.results.analyzer_results.point_estimate_result import (
            CHANCE_MODELS,
        )

        assert cls.CHANCE_MODEL in CHANCE_MODELS

    def test_chance_models(self):
        """Which chance agreement each coefficient builds."""
        from interrater.intermediates.results.analyzer_results import result_class_for

        expected = {
            "fleiss_kappa": "pooled", "scotts_pi": "pooled",
            "cohen_kappa": "per_rater", "conger_kappa": "per_rater", "light_kappa": "per_rater",
            "brennan_prediger": "uniform", "gwet_ac1": "gwet",
            "krippendorff_alpha": "krippendorff",
        }
        assert {c: result_class_for(c).CHANCE_MODEL for c in expected} == expected

    def test_base_declares_none(self):
        assert PointEstimateResult.CHANCE_MODEL == ""

    def test_result_summary_carries_it(self):
        r = FleissKappaResult(
            point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None, **_pooled(0.6),
        )
        assert r.summary()["chance_model"] == "pooled"

    def test_permutation_summary_carries_it(self):
        r = PairwisePermutationResult(**_pairwise_kwargs())
        assert r.summary()["chance_model"] == "per_rater"

    def test_one_class_per_coefficient(self):
        from interrater.intermediates.results.analyzer_results import COEFFICIENT_RESULTS

        assert sorted(COEFFICIENT_RESULTS.values(), key=lambda c: c.__name__) == sorted(
            self.LEAVES, key=lambda c: c.__name__,
        )
        for coefficient, cls in COEFFICIENT_RESULTS.items():
            assert cls.COEFFICIENT_NAME == coefficient

    def test_every_coefficient_the_package_runs_has_a_name(self):
        from interrater.contracts import (
            PAIRWISE_PERMUTATION_COEFFICIENTS,
            SUBSET_PERMUTATION_COEFFICIENTS,
        )
        from interrater.intermediates.results.analyzer_results import COEFFICIENT_RESULTS

        known = set(COEFFICIENT_RESULTS)
        assert PAIRWISE_PERMUTATION_COEFFICIENTS <= known
        assert SUBSET_PERMUTATION_COEFFICIENTS <= known

    def test_names_are_greek(self):
        from interrater.intermediates.results.analyzer_results import result_class_for

        assert result_class_for("fleiss_kappa").PRINTED_NAME == "Fleiss' κ"
        assert result_class_for("scotts_pi").SYMBOL == "π"
        assert result_class_for("krippendorff_alpha").PRINTED_NAME == "Krippendorff's α"

    def test_unknown_name_raises(self):
        from interrater.intermediates.results.analyzer_results import result_class_for

        with pytest.raises(ValueError, match="unknown coefficient 'fleis_kappa'"):
            result_class_for("fleis_kappa")

    def test_printed_result_uses_the_name(self):
        r = FleissKappaResult(
            point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None, **_pooled(0.6),
        )
        assert str(r).startswith("Fleiss' κ = 0.600")


class TestPanelResultChecksOnPointResults:
    """
    PanelResult checks the interval method and the weighting once, for
    every point result. Tests for permutation results are in
    TestPermutationResult.
    """

    # A coefficient with no weighted form, and the fields that build it
    NO_WEIGHTED_FORM = [
        (ScottsPiResult, lambda: _pooled(0.5)),
        (CongerKappaResult, lambda: _conger(0.5)),
        (LightKappaResult, lambda: dict(_light(0.5), n_pairs=3)),
        (PointEstimateResult, lambda: _NOT_UNDER_TEST),
    ]

    @pytest.mark.parametrize("cls, fields", NO_WEIGHTED_FORM)
    def test_no_weighted_form_records_identity(self, cls, fields):
        r = cls(point_estimate=0.5, confidence_interval=_ci_around(0.5, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **fields())
        assert (r.weights_type, r.weight_matrix) == ("identity", None)

    @pytest.mark.parametrize("cls, fields", NO_WEIGHTED_FORM)
    def test_no_weighted_form_must_be_unweighted(self, cls, fields):
        with pytest.raises(ValueError, match="this coefficient has no weighted form"):
            cls(
                point_estimate=0.5, confidence_interval=_ci_around(0.5, "bca"), balance_profile=_bp(), ci_method="bca",
                weights_type="linear", random_state=42, weight_matrix=_LINEAR, **fields(),
            )

    def test_weighting_without_a_matrix_refused(self):
        with pytest.raises(ValueError, match="got weights_type 'linear' with no matrix"):
            FleissKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), ci_method="bca",
                weights_type="linear", random_state=42, weight_matrix=None, **_pooled(0.6, weighted=True),
            )

    def test_parametric_null_refused_names_why(self):
        with pytest.raises(ValueError, match="does not implement a parametric null"):
            KrippendorffAlphaResult(
                point_estimate=0.65, confidence_interval=_ci_around(0.65, "parametric_null"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="parametric_null",
                **_alpha(0.65),
            )

    @pytest.mark.parametrize("cls, fields", [
        (FleissKappaResult, lambda: _pooled(0.6)),
        (ScottsPiResult, lambda: _pooled(0.6)),
        (CohenKappaResult, lambda: _cohen(0.6)),
    ])
    def test_parametric_null_allowed_where_implemented(self, cls, fields):
        r = cls(point_estimate=0.6, confidence_interval=_ci_around(0.6, "parametric_null"), balance_profile=_bp(), weights_type="identity", random_state=None, weight_matrix=None, ci_method="parametric_null", **fields())
        assert r.ci_method == "parametric_null"

    def test_error_prefix(self):
        with pytest.raises(ValueError, match=r"\[PanelResult\] Error"):
            KrippendorffAlphaResult(
                point_estimate=0.65, confidence_interval=_ci_around(0.65, "invalid"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="invalid",
                **_alpha(0.65),
            )


class TestPermutationResult:
    """Base class: coefficient_name, ci_method, balance_profile."""

    def test_valid_construction(self):
        r = PermutationResult(coefficient_name="cohen_kappa", ci_method="percentile", balance_profile=_bp(), rater_profile=_RATERS, weights_type="identity", random_state=42, weight_matrix=None)
        assert r.coefficient_name == "cohen_kappa"
        assert r.ci_method == "percentile"

    def test_is_panel_result(self):
        r = PermutationResult(coefficient_name="cohen_kappa", ci_method="bca", balance_profile=_bp(), rater_profile=_RATERS, weights_type="identity", random_state=42, weight_matrix=None)
        assert isinstance(r, PanelResult)

    def test_coefficient_name_not_str(self):
        """Non-str coefficient_name raises TypeError (not ValueError)."""
        with pytest.raises(TypeError, match="coefficient_name must be str"):
            PermutationResult(coefficient_name=42, ci_method="percentile", balance_profile=_bp(), rater_profile=_RATERS, weights_type="identity", random_state=42, weight_matrix=None)

    def test_coefficient_name_empty(self):
        with pytest.raises(ValueError, match="coefficient_name must be non-empty"):
            PermutationResult(coefficient_name="", ci_method="percentile", balance_profile=_bp(), rater_profile=_RATERS, weights_type="identity", random_state=42, weight_matrix=None)

    def test_ci_method_not_str(self):
        with pytest.raises(TypeError, match="ci_method must be str"):
            PermutationResult(coefficient_name="cohen_kappa", ci_method=42, balance_profile=_bp(), rater_profile=_RATERS, weights_type="identity", random_state=42, weight_matrix=None)

    def test_ci_method_parametric_null(self):
        """parametric_null is not available for permutation results."""
        with pytest.raises(ValueError, match="ci_method must be"):
            PermutationResult(coefficient_name="cohen_kappa", ci_method="parametric_null", balance_profile=_bp(), rater_profile=_RATERS, weights_type="identity", random_state=42, weight_matrix=None)

    def test_ci_method_invalid(self):
        with pytest.raises(ValueError, match="ci_method must be"):
            PermutationResult(coefficient_name="cohen_kappa", ci_method="invalid", balance_profile=_bp(), rater_profile=_RATERS, weights_type="identity", random_state=42, weight_matrix=None)

    def test_balance_profile_none(self):
        with pytest.raises(ValueError, match="balance_profile must not be None"):
            PermutationResult(coefficient_name="cohen_kappa", ci_method="percentile", balance_profile=None, rater_profile=_RATERS, weights_type="identity", random_state=42, weight_matrix=None)

    def test_balance_profile_wrong_type(self):
        with pytest.raises(TypeError, match="balance_profile must be BalanceProfile"):
            PermutationResult(coefficient_name="cohen_kappa", ci_method="percentile", balance_profile={"n_raters": 3}, rater_profile=_RATERS, weights_type="identity", random_state=42, weight_matrix=None)

    def test_summary_keys(self):
        d = PermutationResult(coefficient_name="fleiss_kappa", ci_method="bca", balance_profile=_bp(), rater_profile=_RATERS, weights_type="identity", random_state=42, weight_matrix=None).summary()
        assert d["coefficient_name"] == "fleiss_kappa"
        assert d["ci_method"] == "bca"
        assert d["weights_type"] == "identity"
        assert d["weight_matrix"] is None
        assert isinstance(d["balance"], dict)

    # -- The weighting the mean was computed under --------------------------- #

    LINEAR = [[1.0, 0.5, 0.0], [0.5, 1.0, 0.5], [0.0, 0.5, 1.0]]

    def test_weighted_records_its_matrix(self):
        d = PermutationResult(coefficient_name="fleiss_kappa", ci_method="percentile", balance_profile=_bp(), rater_profile=_RATERS, weights_type="linear", random_state=42, weight_matrix=self.LINEAR).summary()
        assert d["weights_type"] == "linear"
        assert d["weight_matrix"] == self.LINEAR

    def test_unknown_weights_type_refused(self):
        with pytest.raises(ValueError, match="weights_type must be one of"):
            PermutationResult(coefficient_name="fleiss_kappa", ci_method="percentile", balance_profile=_bp(), rater_profile=_RATERS, weights_type="cubic", random_state=42, weight_matrix=self.LINEAR)

    def test_weighting_without_a_matrix_refused(self):
        with pytest.raises(ValueError, match="got weights_type 'linear' with no matrix"):
            PermutationResult(coefficient_name="fleiss_kappa", ci_method="percentile", balance_profile=_bp(), rater_profile=_RATERS, weights_type="linear", random_state=42, weight_matrix=None)

    def test_matrix_without_a_weighting_refused(self):
        with pytest.raises(ValueError, match="got weights_type 'identity' with a matrix"):
            PermutationResult(coefficient_name="fleiss_kappa", ci_method="percentile", balance_profile=_bp(), rater_profile=_RATERS, weights_type="identity", random_state=42, weight_matrix=self.LINEAR)

    def test_non_square_matrix_refused(self):
        with pytest.raises(ValueError, match=r"weight_matrix must be square, got shape \(2, 3\)"):
            PermutationResult(coefficient_name="fleiss_kappa", ci_method="percentile", balance_profile=_bp(), rater_profile=_RATERS, weights_type="custom", random_state=42, weight_matrix=self.LINEAR[:2])

    @pytest.mark.parametrize("coefficient", ["scotts_pi", "conger_kappa"])
    def test_no_weighted_form_must_be_unweighted(self, coefficient):
        with pytest.raises(ValueError, match="this coefficient has no weighted form"):
            PermutationResult(coefficient_name=coefficient, ci_method="percentile", balance_profile=_bp(), rater_profile=_RATERS, weights_type="linear", random_state=42, weight_matrix=self.LINEAR)

    def test_unit_with_other_weights_refused(self):
        """The mean is weighted as its units are; a container that says otherwise is refused."""
        with pytest.raises(ValueError, match="pair \\(0, 1\\) was computed with weights_type 'identity'"):
            PairwisePermutationResult(**_pairwise_kwargs(weights_type="linear", random_state=42, weight_matrix=self.LINEAR))

    def test_error_prefix(self):
        with pytest.raises(ValueError, match=r"\[PermutationResult\] Error"):
            PermutationResult(coefficient_name="", ci_method="percentile", balance_profile=_bp(), rater_profile=_RATERS, weights_type="identity", random_state=42, weight_matrix=None)


# ============================================================================ #
#                     PairwisePermutationResult                                #
# ============================================================================ #


class TestPairwisePermutationResultConstruction:
    """Valid construction with and without bootstrap."""

    def test_without_mean_bootstrap(self):
        r = PairwisePermutationResult(**_pairwise_kwargs())
        assert r.n_pairs == 3
        assert r.mean_over_pairs == PAIRWISE_MEAN
        assert r.bootstrap_mean_method is None
        # The per-pair bootstrap always runs
        assert all(
            unit.confidence_interval is not None
            for unit in r.pair_results.values()
        )

    def test_with_bootstrap(self):
        r = PairwisePermutationResult(**_pairwise_with_bootstrap())
        assert r.bootstrap_mean_method == "correlated"
        assert r.bootstrap_ci_of_mean.as_tuple() == (0.45, 0.55)
        assert len(r.bootstrap_ci_of_mean.draws) == 3

    def test_independent_method(self):
        r = PairwisePermutationResult(
            **_pairwise_with_bootstrap(bootstrap_mean_method="independent")
        )
        assert r.bootstrap_mean_method == "independent"

    def test_is_permutation_result(self):
        r = PairwisePermutationResult(**_pairwise_kwargs())
        assert isinstance(r, PermutationResult)
        assert isinstance(r, PanelResult)

    def test_each_pair_is_its_coefficient_result(self):
        """A pair is a CohenKappaResult, with everything one carries."""
        r = PairwisePermutationResult(**_pairwise_kwargs())
        pair = r.pair_results[(0, 1)]
        assert isinstance(pair, CohenKappaResult)
        assert pair.point_estimate == 0.6
        assert pair.kappa_max == 1.0
        assert pair.balance_profile.n_subjects == 4


class TestPairwisePermutationResultValidation:
    """Each validation constraint tested with one failing input."""

    def test_pair_results_not_dict(self):
        with pytest.raises(TypeError, match="pair_results must be a dict"):
            PairwisePermutationResult(
                **_pairwise_kwargs(pair_results=[(0, 1, 0.6)])
            )

    def test_pair_results_bad_keys(self):
        with pytest.raises(
            ValueError, match="pair_results keys must be sorted tuples of 2",
        ):
            PairwisePermutationResult(**_pairwise_kwargs(
                pair_results={i: _unit(v) for i, v in enumerate(PAIRS.values())},
            ))

    def test_pair_results_unsorted_key(self):
        units = _units(PAIRS)
        units[(2, 1)] = units.pop((1, 2))
        with pytest.raises(ValueError, match=r"got \(2, 1\)"):
            PairwisePermutationResult(**_pairwise_kwargs(pair_results=units))

    def test_no_seed_rejected(self):
        """Every pair is bootstrapped, so the container always has a seed."""
        with pytest.raises(ValueError, match="random_state must be the seed every bootstrap"):
            PairwisePermutationResult(**_pairwise_kwargs(random_state=None))

    def test_unit_with_another_seed_rejected(self):
        """Every pair's bootstrap is spawned from the container's seed."""
        units = _units(PAIRS)
        units[(0, 2)] = dataclasses.replace(units[(0, 2)], random_state=7)
        with pytest.raises(ValueError, match="records random_state 7, not 42"):
            PairwisePermutationResult(**_pairwise_kwargs(pair_results=units))

    def test_parent_checked_before_my_fields(self):
        """Parents first: a bad seed is reported before a bad n_pairs."""
        with pytest.raises(TypeError, match="random_state must be int or None"):
            PairwisePermutationResult(**_pairwise_kwargs(random_state="42", n_pairs=0))

    @pytest.mark.parametrize("name, match", [
        ("n_pairs", "n_pairs must be int"), ("mean_over_pairs", "mean_over_pairs must be float"),
    ])
    def test_bool_refused_as_number(self, name, match):
        """bool is a subclass of int (PEP 285): True would otherwise pass as 1."""
        with pytest.raises(TypeError, match=match):
            PairwisePermutationResult(**_pairwise_kwargs(**{name: True}))

    def test_n_pairs_not_int(self):
        """Non-int n_pairs raises TypeError."""
        with pytest.raises(TypeError, match="n_pairs must be int"):
            PairwisePermutationResult(**_pairwise_kwargs(n_pairs=3.0))

    def test_n_pairs_zero(self):
        """n_pairs must be >= 1."""
        with pytest.raises(ValueError, match="n_pairs must be >= 1"):
            PairwisePermutationResult(**_pairwise_kwargs(n_pairs=0))

    def test_n_pairs_not_every_pair(self):
        """Three raters have C(3, 2) = 3 pairs, never 5."""
        with pytest.raises(ValueError, match=r"3 raters have C\(3, 2\) = 3"):
            PairwisePermutationResult(**_pairwise_kwargs(n_pairs=5))

    def test_pair_left_out_refused(self):
        """
        A pair dropped, and n_pairs lowered to match: the mean would be over
        part of the panel. An analysis keeps every pair, NotComputed or not.
        """
        units = _units(PAIRS)
        del units[(1, 2)]
        with pytest.raises(ValueError, match=r"there are 2 pairs, but 3 raters have C\(3, 2\) = 3"):
            PairwisePermutationResult(**_pairwise_kwargs(pair_results=units, n_pairs=2))

    def test_bool_rater_index_in_key_refused(self):
        """bool is a subclass of int (PEP 285): (False, 1) would otherwise pass as (0, 1)."""
        units = _units(PAIRS)
        units = {((False, 1) if key == (0, 1) else key): unit for key, unit in units.items()}
        with pytest.raises(ValueError, match="keys must be sorted tuples"):
            PairwisePermutationResult(**_pairwise_kwargs(pair_results=units))

    def test_entries_fewer_than_n_pairs(self):
        units = _units(PAIRS)
        del units[(1, 2)]
        with pytest.raises(ValueError, match="pair_results has 2 entries but there are 3 pairs"):
            PairwisePermutationResult(**_pairwise_kwargs(pair_results=units))

    def test_pair_must_be_a_result(self):
        """A bare number is no longer a pair: a pair is a result."""
        units = _units(PAIRS)
        units[(0, 2)] = 0.4
        with pytest.raises(TypeError, match=r"pair \(0, 2\) must be a result or NotComputed"):
            PairwisePermutationResult(**_pairwise_kwargs(pair_results=units))

    def test_pair_must_be_its_coefficients_class(self):
        units = _units(PAIRS)
        units[(0, 2)] = _unit(0.4, "fleiss_kappa")
        with pytest.raises(
            TypeError,
            match=r"pair \(0, 2\) is a FleissKappaResult, but cohen_kappa pairs are CohenKappaResult",
        ):
            PairwisePermutationResult(**_pairwise_kwargs(pair_results=units))

    def test_pair_must_have_an_interval(self):
        """The per-pair bootstrap always runs: no config turns it off, so a
        computed pair without a bootstrap interval can only be a bug."""
        units = _units(PAIRS)
        units[(0, 2)] = CohenKappaResult(
            point_estimate=0.4, confidence_interval=_parametric_ci(), balance_profile=_bp(), ci_method="parametric_null",
            weights_type="identity", random_state=None, weight_matrix=None, **_cohen(0.4),
        )
        with pytest.raises(
            TypeError,
            match=r"pair \(0, 2\) has no bootstrap interval; the per-pair bootstrap always runs",
        ):
            PairwisePermutationResult(**_pairwise_kwargs(pair_results=units))

    def test_pair_must_share_the_ci_method(self):
        units = _units(PAIRS)
        units[(0, 2)] = _unit(0.4, ci=_ci(
            0.3, 0.5, method_intended="bca", method_used="bca",
            acceleration=0.0, bias_correction=0.0,
        ))
        with pytest.raises(ValueError, match=r"pair \(0, 2\) was built with ci_method 'bca', not 'percentile'"):
            PairwisePermutationResult(**_pairwise_kwargs(pair_results=units))

    def test_mean_must_be_the_pairs_mean(self):
        """A mean that disagrees with its own pairs was built from something else."""
        with pytest.raises(ValueError, match="the mean is 0.6, but the pairs' defined point estimates average 0.5"):
            PairwisePermutationResult(**_pairwise_kwargs(mean_over_pairs=0.6))

    def test_not_computed_pair_left_out_of_the_mean(self):
        units = _units(PAIRS)
        units[(1, 2)] = NotComputed(reason="raters 1, 2 share 0 subjects")
        r = PairwisePermutationResult(**_pairwise_kwargs(
            pair_results=units, mean_over_pairs=0.5,  # (0.6 + 0.4) / 2
        ))
        assert r.pair_results[(1, 2)].reason == "raters 1, 2 share 0 subjects"

    def test_no_pair_computed_mean_is_nan(self):
        units = {key: NotComputed(reason="share 0 subjects") for key in PAIRS}
        r = PairwisePermutationResult(**_pairwise_kwargs(
            pair_results=units, mean_over_pairs=float("nan"),
        ))
        assert math.isnan(r.mean_over_pairs)

    def test_mean_not_numeric(self):
        with pytest.raises(TypeError, match="mean_over_pairs must be float"):
            PairwisePermutationResult(**_pairwise_kwargs(mean_over_pairs="0.5"))

    def test_bootstrap_mean_method_invalid(self):
        with pytest.raises(ValueError, match="bootstrap_mean_method must be"):
            PairwisePermutationResult(**_pairwise_with_bootstrap(
                bootstrap_mean_method="invalid",
            ))

    def test_bootstrap_fields_without_method(self):
        """Bootstrap data present but bootstrap_mean_method is None."""
        with pytest.raises(ValueError, match="bootstrap_mean_method must be set"):
            PairwisePermutationResult(**_pairwise_kwargs(
                bootstrap_ci_of_mean=(0.4, 0.6),
            ))

    def test_method_without_bootstrap_fields(self):
        """bootstrap_mean_method set but no bootstrap data."""
        with pytest.raises(
            ValueError, match="no mean bootstrap fields are populated"
        ):
            PairwisePermutationResult(**_pairwise_kwargs(
                bootstrap_mean_method="correlated",
            ))

    def test_bootstrap_ci_of_mean_must_be_an_interval(self):
        """Bounds ordering is the interval's business; its type is ours."""
        with pytest.raises(TypeError, match="must be BootstrapCIResult"):
            PairwisePermutationResult(**_pairwise_with_bootstrap(
                bootstrap_ci_of_mean=(0.7, 0.3),
            ))

    def test_bootstrap_ci_of_mean_must_be_asked_for_my_ci_method(self):
        """A BCa fallback interval on a percentile result is refused."""
        with pytest.raises(ValueError, match="but my ci_method is 'percentile'"):
            PairwisePermutationResult(**_pairwise_with_bootstrap(
                bootstrap_ci_of_mean=_ci(
                    0.45, 0.55, n_resamples=3, method_intended="bca",
                ),
            ))

    def test_pairs_may_fail_independently(self):
        """The reason each pair carries its own interval object.

        One pair with few shared subjects can lose draws, or lose all of
        them, while its neighbours return ordinary intervals. A single
        shared summary could not say that.
        """
        r = PairwisePermutationResult(**_pairwise_with_bootstrap(
            pair_results={
                (0, 1): _unit(0.6, ci=_ci(0.50, 0.70)),
                (0, 2): _unit(0.4, ci=_ci(0.30, 0.50, n_failed=137)),
                (1, 2): _unit(0.5, ci=_undefined_ci(method_intended="percentile")),
            },
        ))
        cis = {key: unit.confidence_interval for key, unit in r.pair_results.items()}
        assert cis[(0, 1)].n_failed == 0
        assert cis[(0, 2)].n_failed == 137
        assert cis[(1, 2)].method_used is None
        assert cis[(1, 2)].is_defined is False

    def test_draws_may_be_left_out(self):
        """NotComputed is what keep_draws: false leaves; the intervals stay."""
        r = PairwisePermutationResult(**_pairwise_kwargs(
            pair_results=_units(PAIRS, keep_draws=False),
        ))
        for unit in r.pair_results.values():
            assert isinstance(unit.confidence_interval.draws, NotComputed)
            assert unit.confidence_interval.is_defined

    def test_draws_kept_for_every_pair_or_none(self):
        """keep_draws applies to the whole analysis, so a mix is a bug."""
        units = _units(PAIRS)
        units[(0, 2)] = _unit(0.4, keep_draws=False)
        with pytest.raises(
            ValueError,
            match="some pairs kept their draws and others did not; keep_draws applies to every pair",
        ):
            PairwisePermutationResult(**_pairwise_kwargs(pair_results=units))

    def test_not_computed_pair_does_not_count_as_a_mix(self):
        """A pair with no result has no draws to keep either way."""
        units = _units(PAIRS)
        units[(1, 2)] = NotComputed(reason="raters 1, 2 share 0 subjects")
        PairwisePermutationResult(**_pairwise_kwargs(
            pair_results=units, mean_over_pairs=0.5,
        ))

    def test_draws_kept_past_the_old_limit(self):
        """2.0.0 refused draws above 20 pairs; there is no limit now."""
        values = _many_units(7, 2)
        r = PairwisePermutationResult(**_pairwise_kwargs(
            rater_profile=_raters(7),
            pair_results=_units(values),
            n_pairs=len(values),
        ))
        assert sum(
            isinstance(unit.confidence_interval.draws, np.ndarray)
            for unit in r.pair_results.values()
        ) == 21

    def test_error_prefix(self):
        with pytest.raises(
            TypeError, match=r"\[PairwisePermutationResult\] Error"
        ):
            PairwisePermutationResult(
                **_pairwise_kwargs(pair_results="not a dict")
            )

    def test_parent_validation_propagated(self):
        """Parent error messages are wrapped with child prefix."""
        with pytest.raises(
            TypeError, match=r"\[PairwisePermutationResult\] Error"
        ):
            PairwisePermutationResult(**_pairwise_kwargs(
                balance_profile={"not": "a profile"},
            ))


class TestPairwisePermutationResultStr:
    """__str__ output."""

    def test_no_bootstrap(self):
        s = str(PairwisePermutationResult(**_pairwise_kwargs()))
        assert s.startswith("Pairwise Cohen's κ, 3 pairs: mean = 0.500 (no interval for the mean)")
        assert "each pair on the subjects both raters rated" in s

    def test_with_bootstrap(self):
        s = str(PairwisePermutationResult(**_pairwise_with_bootstrap()))
        assert "95% CI" in s
        assert "correlated" in s


class TestPairwisePermutationResultSummary:
    """summary() returns observed + bootstrap keys."""

    def test_no_bootstrap(self):
        d = PairwisePermutationResult(**_pairwise_kwargs()).summary()
        assert d["n_pairs"] == 3
        assert d["mean_over_pairs"] == PAIRWISE_MEAN
        assert d["coefficient_name"] == "cohen_kappa"
        # Tuple keys stringified for JSON; each pair is its own summary
        assert d["raters"]["rater_names"] == ["ann", "bob", "cat"]
        first = d["pair_results"][0]
        assert (first["raters"], first["positions"]) == (["ann", "bob"], [0, 1])
        assert first["result"]["point_estimate"] == 0.6
        assert first["result"]["ci_lower"] == 0.40

    def test_with_bootstrap(self):
        d = PairwisePermutationResult(**_pairwise_with_bootstrap()).summary()
        assert d["bootstrap_mean_method"] == "correlated"
        assert d["mean_ci_lower"] == 0.45
        assert d["mean_ci_upper"] == 0.55
        # The mean's draws are the ones its interval holds
        draws = _ci(0.45, 0.55, n_resamples=3).draws
        assert d["bootstrap_draws_mean"] == pytest.approx(np.mean(draws))
        assert d["bootstrap_se"] == pytest.approx(np.std(draws, ddof=1))
        assert "bootstrap_n" not in d
        assert len(d["pair_results"]) == 3

    def test_not_computed_pair(self):
        units = _units(PAIRS)
        units[(1, 2)] = NotComputed(reason="raters 1, 2 share 0 subjects")
        d = PairwisePermutationResult(**_pairwise_kwargs(
            pair_results=units, mean_over_pairs=0.5,
        )).summary()
        assert d["pair_results"][2]["result"] == {
            "not_computed": "raters 1, 2 share 0 subjects",
        }

    def test_draws_not_kept(self):
        d = PairwisePermutationResult(**_pairwise_kwargs(
            pair_results=_units(PAIRS, keep_draws=False),
        )).summary()
        assert d["pair_results"][0]["result"]["bootstrap_se"] == {
            "not_computed": "draws not kept: keep_draws false",
        }


# ============================================================================ #
#                      SubsetPermutationResult                                 #
# ============================================================================ #


class TestSubsetPermutationResultConstruction:
    """Valid construction with and without bootstrap."""

    def test_without_mean_bootstrap(self):
        r = SubsetPermutationResult(**_subset_kwargs())
        assert r.subset_k == 2
        assert r.n_subsets == 3
        assert r.mean_over_subsets == SUBSET_K2_MEAN
        assert r.bootstrap_mean_method is None
        # The per-subset bootstrap always runs
        assert all(
            unit.confidence_interval is not None
            for unit in r.subset_results.values()
        )

    def test_with_bootstrap(self):
        r = SubsetPermutationResult(**_subset_with_bootstrap())
        assert r.bootstrap_mean_method == "correlated"
        assert r.bootstrap_ci_of_mean.as_tuple() == (0.45, 0.55)
        assert len(r.bootstrap_ci_of_mean.draws) == 3

    def test_independent_method(self):
        r = SubsetPermutationResult(
            **_subset_with_bootstrap(bootstrap_mean_method="independent")
        )
        assert r.bootstrap_mean_method == "independent"

    def test_is_permutation_result(self):
        r = SubsetPermutationResult(**_subset_kwargs())
        assert isinstance(r, PermutationResult)
        assert isinstance(r, PanelResult)

    def test_k3_single_subset(self):
        """k=3 with 3 raters gives 1 subset."""
        r = SubsetPermutationResult(**_subset_k3_kwargs())
        assert r.subset_k == 3
        assert r.n_subsets == 1
        assert r.mean_over_subsets == SUBSET_K3_MEAN

    def test_each_subset_is_its_coefficient_result(self):
        r = SubsetPermutationResult(**_subset_k3_kwargs())
        subset = r.subset_results[(0, 1, 2)]
        assert isinstance(subset, FleissKappaResult)
        assert subset.point_estimate == 0.55


class TestSubsetPermutationResultValidation:
    """Each validation constraint tested with one failing input."""

    def test_parent_checked_before_my_fields(self):
        """Parents first: a bad seed is reported before a bad subset_k."""
        with pytest.raises(TypeError, match="random_state must be int or None"):
            SubsetPermutationResult(**_subset_kwargs(random_state="42", subset_k=1))

    @pytest.mark.parametrize("name, match", [
        ("subset_k", "subset_k must be int"), ("n_subsets", "n_subsets must be int"),
        ("mean_over_subsets", "mean_over_subsets must be float"),
    ])
    def test_bool_refused_as_number(self, name, match):
        """bool is a subclass of int (PEP 285): True would otherwise pass as 1."""
        with pytest.raises(TypeError, match=match):
            SubsetPermutationResult(**_subset_kwargs(**{name: True}))

    def test_subset_k_not_int(self):
        with pytest.raises(TypeError, match="subset_k must be int"):
            SubsetPermutationResult(**_subset_kwargs(subset_k=2.0))

    def test_subset_k_too_small(self):
        with pytest.raises(ValueError, match="subset_k must be >= 2"):
            SubsetPermutationResult(**_subset_kwargs(subset_k=1))

    def test_subset_results_not_dict(self):
        with pytest.raises(TypeError, match="subset_results must be a dict"):
            SubsetPermutationResult(**_subset_kwargs(
                subset_results=[(0, 1, 0.6)],
            ))

    def test_subset_results_bad_keys(self):
        """Keys must be k-tuples matching subset_k."""
        with pytest.raises(
            ValueError, match="subset_results keys must be sorted tuples of 3",
        ):
            SubsetPermutationResult(**_subset_k3_kwargs(
                subset_results={(0, 1): _unit(0.55, "fleiss_kappa")},
            ))

    def test_n_subsets_not_int(self):
        with pytest.raises(TypeError, match="n_subsets must be int"):
            SubsetPermutationResult(**_subset_kwargs(n_subsets=3.0))

    def test_n_subsets_zero(self):
        with pytest.raises(ValueError, match="n_subsets must be >= 1"):
            SubsetPermutationResult(**_subset_kwargs(n_subsets=0))

    def test_n_subsets_not_every_subset(self):
        """Three raters have C(3, 2) = 3 subsets of two, never 5."""
        with pytest.raises(ValueError, match=r"3 raters have C\(3, 2\) = 3"):
            SubsetPermutationResult(**_subset_kwargs(n_subsets=5))

    def test_subset_left_out_refused(self):
        """A subset dropped, and n_subsets lowered to match."""
        units = _units(SUBSETS_K2, "fleiss_kappa")
        del units[(1, 2)]
        with pytest.raises(ValueError, match=r"there are 2 subsets, but 3 raters have C\(3, 2\) = 3"):
            SubsetPermutationResult(**_subset_kwargs(subset_results=units, n_subsets=2))

    def test_entries_fewer_than_n_subsets(self):
        units = _units(SUBSETS_K2, "fleiss_kappa")
        del units[(1, 2)]
        with pytest.raises(ValueError, match="subset_results has 2 entries but there are 3 subsets"):
            SubsetPermutationResult(**_subset_kwargs(subset_results=units))

    def test_subset_must_be_its_coefficients_class(self):
        units = _units(SUBSETS_K2, "fleiss_kappa")
        units[(0, 2)] = _unit(0.4, "gwet_ac1")
        with pytest.raises(
            TypeError,
            match=r"subset \(0, 2\) is a GwetsAC1Result, but fleiss_kappa subsets are FleissKappaResult",
        ):
            SubsetPermutationResult(**_subset_kwargs(subset_results=units))

    def test_subset_must_have_an_interval(self):
        units = _units(SUBSETS_K2, "fleiss_kappa")
        units[(0, 2)] = FleissKappaResult(
            point_estimate=0.4, confidence_interval=_parametric_ci(), balance_profile=_bp(), ci_method="parametric_null",
            weights_type="identity", random_state=None, weight_matrix=None, **_pooled(0.4),
        )
        with pytest.raises(
            TypeError,
            match=r"subset \(0, 2\) has no bootstrap interval; the per-subset bootstrap always runs",
        ):
            SubsetPermutationResult(**_subset_kwargs(subset_results=units))

    def test_mean_must_be_the_subsets_mean(self):
        with pytest.raises(ValueError, match="the subsets' defined point estimates average 0.5"):
            SubsetPermutationResult(**_subset_kwargs(mean_over_subsets=0.6))

    def test_not_computed_subset_left_out_of_the_mean(self):
        units = _units(SUBSETS_K2, "fleiss_kappa")
        units[(1, 2)] = NotComputed(reason="raters 1, 2: 1 subjects rated by at least two of them")
        r = SubsetPermutationResult(**_subset_kwargs(
            subset_results=units, mean_over_subsets=0.5,  # (0.6 + 0.4) / 2
        ))
        assert isinstance(r.subset_results[(1, 2)], NotComputed)

    def test_mean_not_numeric(self):
        with pytest.raises(TypeError, match="mean_over_subsets must be float"):
            SubsetPermutationResult(**_subset_kwargs(mean_over_subsets="0.5"))

    def test_bootstrap_mean_method_invalid(self):
        with pytest.raises(ValueError, match="bootstrap_mean_method must be"):
            SubsetPermutationResult(**_subset_with_bootstrap(
                bootstrap_mean_method="invalid",
            ))

    def test_bootstrap_fields_without_method(self):
        with pytest.raises(ValueError, match="bootstrap_mean_method must be set"):
            SubsetPermutationResult(**_subset_kwargs(
                bootstrap_ci_of_mean=(0.4, 0.6),
            ))

    def test_method_without_bootstrap_fields(self):
        with pytest.raises(
            ValueError, match="no mean bootstrap fields are populated"
        ):
            SubsetPermutationResult(**_subset_kwargs(
                bootstrap_mean_method="correlated",
            ))

    def test_bootstrap_ci_of_mean_must_be_an_interval(self):
        """Bounds ordering is the interval's business; its type is ours."""
        with pytest.raises(TypeError, match="must be BootstrapCIResult"):
            SubsetPermutationResult(**_subset_with_bootstrap(
                bootstrap_ci_of_mean=(0.7, 0.3),
            ))

    def test_bootstrap_ci_of_mean_must_be_asked_for_my_ci_method(self):
        """A BCa fallback interval on a percentile result is refused."""
        with pytest.raises(ValueError, match="but my ci_method is 'percentile'"):
            SubsetPermutationResult(**_subset_with_bootstrap(
                bootstrap_ci_of_mean=_ci(
                    0.45, 0.55, n_resamples=3, method_intended="bca",
                ),
            ))

    def test_subsets_may_fail_independently(self):
        """Routine here rather than exceptional.

        A subset with few measurable subjects can lose draws, or all of
        them, while its siblings on the same data come back normally.
        """
        r = SubsetPermutationResult(**_subset_with_bootstrap(
            subset_results={
                (0, 1): _unit(0.6, "fleiss_kappa", ci=_ci(0.50, 0.70)),
                (0, 2): _unit(0.4, "fleiss_kappa", ci=_ci(0.30, 0.50, n_failed=137)),
                (1, 2): _unit(
                    0.5, "fleiss_kappa",
                    ci=_undefined_ci(method_intended="percentile"),
                ),
            },
        ))
        cis = {key: unit.confidence_interval for key, unit in r.subset_results.items()}
        assert cis[(0, 1)].n_failed == 0
        assert cis[(0, 2)].n_failed == 137
        assert cis[(1, 2)].method_used is None
        assert cis[(1, 2)].is_defined is False

    def test_draws_may_be_left_out(self):
        """NotComputed is what keep_draws: false leaves; the intervals stay."""
        r = SubsetPermutationResult(**_subset_kwargs(
            subset_results=_units(SUBSETS_K2, "fleiss_kappa", keep_draws=False),
        ))
        for unit in r.subset_results.values():
            assert isinstance(unit.confidence_interval.draws, NotComputed)
            assert unit.confidence_interval.is_defined

    def test_draws_kept_for_every_subset_or_none(self):
        units = _units(SUBSETS_K2, "fleiss_kappa")
        units[(0, 2)] = _unit(0.4, "fleiss_kappa", keep_draws=False)
        with pytest.raises(
            ValueError,
            match="some subsets kept their draws and others did not; keep_draws applies to every subset",
        ):
            SubsetPermutationResult(**_subset_kwargs(subset_results=units))

    def test_draws_kept_past_the_old_limit(self):
        """2.0.0 refused draws above 120 subsets; there is no limit now."""
        values = _many_units(17, 2)
        r = SubsetPermutationResult(**_subset_kwargs(
            rater_profile=_raters(17),
            subset_results=_units(values, "fleiss_kappa"),
            n_subsets=len(values),
        ))
        assert sum(
            isinstance(unit.confidence_interval.draws, np.ndarray)
            for unit in r.subset_results.values()
        ) == 136

    def test_error_prefix(self):
        with pytest.raises(
            TypeError, match=r"\[SubsetPermutationResult\] Error"
        ):
            SubsetPermutationResult(
                **_subset_kwargs(subset_results="not a dict")
            )

    def test_parent_validation_propagated(self):
        """Parent error messages are wrapped with child prefix."""
        with pytest.raises(
            TypeError, match=r"\[SubsetPermutationResult\] Error"
        ):
            SubsetPermutationResult(**_subset_kwargs(
                balance_profile={"not": "a profile"},
            ))


class TestSubsetPermutationResultStr:
    """__str__ output."""

    def test_no_bootstrap(self):
        s = str(SubsetPermutationResult(**_subset_kwargs()))
        assert s.startswith("Subsets of 2 raters, Fleiss' κ, 3 subsets: mean = 0.500")
        assert "each subset on the subjects at least two of its raters rated" in s

    def test_with_bootstrap(self):
        s = str(SubsetPermutationResult(**_subset_with_bootstrap()))
        assert "95% CI" in s
        assert "correlated" in s


class TestSubsetPermutationResultSummary:
    """summary() returns observed + bootstrap keys."""

    def test_no_bootstrap(self):
        d = SubsetPermutationResult(**_subset_kwargs()).summary()
        assert d["subset_k"] == 2
        assert d["n_subsets"] == 3
        assert d["mean_over_subsets"] == SUBSET_K2_MEAN
        assert d["coefficient_name"] == "fleiss_kappa"
        # Tuple keys stringified for JSON; each subset is its own summary
        first = d["subset_results"][0]
        assert (first["raters"], first["positions"]) == (["ann", "bob"], [0, 1])
        assert first["result"]["point_estimate"] == 0.6

    def test_with_bootstrap(self):
        d = SubsetPermutationResult(**_subset_with_bootstrap()).summary()
        assert d["bootstrap_mean_method"] == "correlated"
        assert d["mean_ci_lower"] == 0.45
        assert d["mean_ci_upper"] == 0.55
        # The mean's draws are the ones its interval holds
        draws = _ci(0.45, 0.55, n_resamples=3).draws
        assert d["bootstrap_draws_mean"] == pytest.approx(np.mean(draws))
        assert d["bootstrap_se"] == pytest.approx(np.std(draws, ddof=1))
        assert "bootstrap_n" not in d
        assert len(d["subset_results"]) == 3

    def test_not_computed_subset(self):
        units = _units(SUBSETS_K2, "fleiss_kappa")
        units[(1, 2)] = NotComputed(reason="raters 1, 2 share 0 subjects")
        d = SubsetPermutationResult(**_subset_kwargs(
            subset_results=units, mean_over_subsets=0.5,
        )).summary()
        assert d["subset_results"][2]["result"] == {
            "not_computed": "raters 1, 2 share 0 subjects",
        }


# -- Draws of the mean agree with its interval: pairwise and subset alike --- #

_PERMUTATION_KINDS = [
    pytest.param((PairwisePermutationResult, _pairwise_kwargs), id="pairwise"),
    pytest.param((SubsetPermutationResult, _subset_kwargs), id="subset"),
]


@pytest.mark.parametrize("kind", _PERMUTATION_KINDS)
class TestPermutationDrawsMatchIntervals:
    """The mean's draws live on the mean's interval, which checks them
    itself; the summary describes the usable ones."""

    def test_every_mean_draw_failed_is_consistent(self, kind):
        cls, kwargs = kind
        r = cls(**kwargs(
            bootstrap_mean_method="correlated",
            bootstrap_ci_of_mean=_undefined_ci(method_intended="percentile"),
        ))
        d = r.summary()
        assert d["bootstrap_draws_mean"] is None
        assert d["bootstrap_se"] is None

    def test_nan_mean_draw_does_not_poison_the_summary(self, kind):
        """One NaN draw of the mean used to make both numbers NaN."""
        cls, kwargs = kind
        d = cls(**kwargs(
            bootstrap_mean_method="correlated",
            bootstrap_ci_of_mean=_ci_from([np.nan, 0.4, 0.5, 0.6]),
        )).summary()
        assert d["bootstrap_draws_mean"] == pytest.approx(0.5)
        assert d["bootstrap_se"] == pytest.approx(0.1)


# ============================================================================ #
#                         MultiKSubsetResult                                   #
# ============================================================================ #


class TestMultiKSubsetResultConstruction:
    """Valid construction with single and multiple k values."""

    def test_two_ks(self):
        r = MultiKSubsetResult(**_multi_k_kwargs())
        assert r.ks == [2, 3]
        assert len(r.per_k_results) == 2
        assert r.per_k_results[2].subset_k == 2
        assert r.per_k_results[3].subset_k == 3

    def test_single_k(self):
        """Single k produces a dict with one key."""
        bp = _bp()
        result_k2 = SubsetPermutationResult(
            coefficient_name="fleiss_kappa",
            ci_method="percentile",
            balance_profile=bp,
            rater_profile=_RATERS,
            weights_type="identity",
            random_state=42, weight_matrix=None,
            subset_results=_units(SUBSETS_K2, "fleiss_kappa"),
            n_subsets=3,
            subset_k=2,
            mean_over_subsets=SUBSET_K2_MEAN,
            bootstrap_mean_method=None,
            bootstrap_ci_of_mean=None,
        )
        r = MultiKSubsetResult(
            coefficient_name="fleiss_kappa",
            ci_method="percentile",
            balance_profile=bp,
            rater_profile=_RATERS,
            weights_type="identity",
            random_state=42, weight_matrix=None,
            per_k_results={2: result_k2},
            ks=[2],
        )
        assert r.ks == [2]
        assert len(r.per_k_results) == 1

    def test_is_permutation_result(self):
        r = MultiKSubsetResult(**_multi_k_kwargs())
        assert isinstance(r, PermutationResult)
        assert isinstance(r, PanelResult)


class TestMultiKSubsetResultToFrame:
    """One frame with every subset of every k, and a column saying which k."""

    def test_k_column_first(self):
        frame = MultiKSubsetResult(**_multi_k_kwargs()).to_frame()
        assert frame.columns[0] == "k"

    def test_every_subset_of_every_k(self):
        """Three subsets of two raters, then the one subset of three."""
        r = MultiKSubsetResult(**_multi_k_kwargs())
        frame = r.to_frame()
        assert list(frame["k"]) == [2, 2, 2, 3]
        for k in r.ks:
            rows = frame[frame["k"] == k].drop(columns="k").reset_index(drop=True)
            pd.testing.assert_frame_equal(rows, r[k].to_frame())


class TestMultiKSubsetResultValidation:
    """Each validation constraint tested with one failing input."""

    def test_per_k_weighting_must_match_the_parent(self):
        """Every k is computed under the same weights as the whole result."""
        linear = [[1.0, 0.5, 0.0], [0.5, 1.0, 0.5], [0.0, 0.5, 1.0]]
        with pytest.raises(ValueError, match="per_k_results\\[2\\] was weighted 'identity', but the parent says 'linear'"):
            MultiKSubsetResult(**_multi_k_kwargs(weights_type="linear", random_state=42, weight_matrix=linear))

    def test_ks_not_list(self):
        with pytest.raises(TypeError, match="ks must be list"):
            MultiKSubsetResult(**_multi_k_kwargs(ks=(2, 3)))

    def test_ks_empty(self):
        with pytest.raises(ValueError, match="ks must not be empty"):
            MultiKSubsetResult(**_multi_k_kwargs(ks=[]))

    def test_ks_element_not_int(self):
        with pytest.raises(TypeError, match="ks elements must be int"):
            MultiKSubsetResult(**_multi_k_kwargs(ks=[2.0, 3]))

    def test_ks_element_bool_refused(self):
        """bool is a subclass of int (PEP 285): True would otherwise pass as 1."""
        with pytest.raises(TypeError, match="ks elements must be int"):
            MultiKSubsetResult(**_multi_k_kwargs(ks=[True, 3]))

    def test_per_k_seed_must_match(self):
        """Every k's bootstraps are spawned from the analysis's one seed."""
        bp = _bp()
        units = {
            key: dataclasses.replace(unit, random_state=7)
            for key, unit in _units(SUBSETS_K2, "fleiss_kappa").items()
        }
        k2 = SubsetPermutationResult(**_subset_kwargs(
            balance_profile=bp, random_state=7, subset_results=units,
        ))
        k3 = SubsetPermutationResult(**_subset_k3_kwargs(balance_profile=bp))
        with pytest.raises(ValueError, match=r"per_k_results\[2\] records random_state 7, but the parent's is 42"):
            MultiKSubsetResult(**_multi_k_kwargs(balance_profile=bp, per_k_results={2: k2, 3: k3}))

    def test_ks_value_too_small(self):
        with pytest.raises(ValueError, match="ks values must be >= 2"):
            MultiKSubsetResult(**_multi_k_kwargs(ks=[1, 3]))

    def test_ks_not_sorted(self):
        with pytest.raises(ValueError, match="ks must be sorted"):
            MultiKSubsetResult(**_multi_k_kwargs(ks=[3, 2]))

    def test_ks_duplicates(self):
        with pytest.raises(ValueError, match="ks must not contain duplicates"):
            MultiKSubsetResult(**_multi_k_kwargs(ks=[2, 2]))

    def test_per_k_results_not_dict(self):
        with pytest.raises(TypeError, match="per_k_results must be dict"):
            MultiKSubsetResult(**_multi_k_kwargs(per_k_results=[]))

    def test_per_k_results_keys_mismatch(self):
        with pytest.raises(ValueError, match="per_k_results keys .* do not match"):
            # ks says [2, 3] but per_k_results only has 2
            kw = _multi_k_kwargs()
            del kw["per_k_results"][3]
            MultiKSubsetResult(**kw)

    def test_per_k_results_value_wrong_type(self):
        with pytest.raises(TypeError, match="must be SubsetPermutationResult"):
            kw = _multi_k_kwargs()
            kw["per_k_results"][2] = "not a result"
            MultiKSubsetResult(**kw)

    def test_cross_validate_coefficient_name(self):
        """Per-k results must share parent's coefficient_name."""
        bp = _bp()
        wrong_result = SubsetPermutationResult(
            coefficient_name="gwet_ac1",  # Mismatch!
            ci_method="percentile",
            balance_profile=bp,
            rater_profile=_RATERS,
            weights_type="identity",
            random_state=42, weight_matrix=None,
            subset_results=_units(SUBSETS_K2, "gwet_ac1"),
            n_subsets=3,
            subset_k=2,
            mean_over_subsets=SUBSET_K2_MEAN,
            bootstrap_mean_method=None,
            bootstrap_ci_of_mean=None,
        )
        with pytest.raises(ValueError, match="coefficient_name="):
            MultiKSubsetResult(
                coefficient_name="fleiss_kappa",
                ci_method="percentile",
                balance_profile=bp,
                rater_profile=_RATERS,
                weights_type="identity",
                random_state=42, weight_matrix=None,
                per_k_results={2: wrong_result},
                ks=[2],
            )

    def test_cross_validate_balance_profile_identity(self):
        """Per-k results must share the same balance_profile object."""
        bp_parent = _bp()
        bp_child = _bp()  # Different object, same content
        result_k2 = SubsetPermutationResult(
            coefficient_name="fleiss_kappa",
            ci_method="percentile",
            balance_profile=bp_child,  # Different object!
            rater_profile=_RATERS,
            weights_type="identity",
            random_state=42, weight_matrix=None,
            subset_results=_units(SUBSETS_K2, "fleiss_kappa"),
            n_subsets=3,
            subset_k=2,
            mean_over_subsets=SUBSET_K2_MEAN,
            bootstrap_mean_method=None,
            bootstrap_ci_of_mean=None,
        )
        with pytest.raises(ValueError, match="different balance_profile"):
            MultiKSubsetResult(
                coefficient_name="fleiss_kappa",
                ci_method="percentile",
                balance_profile=bp_parent,
                rater_profile=_RATERS,
                weights_type="identity",
                random_state=42, weight_matrix=None,
                per_k_results={2: result_k2},
                ks=[2],
            )

    def test_cross_validate_subset_k_matches_key(self):
        """Each per-k result's subset_k must match its dict key."""
        bp = _bp()
        result_wrong_k = SubsetPermutationResult(
            coefficient_name="fleiss_kappa",
            ci_method="percentile",
            balance_profile=bp,
            rater_profile=_RATERS,
            weights_type="identity",
            random_state=42, weight_matrix=None,
            subset_results=_units(SUBSETS_K2, "fleiss_kappa"),
            n_subsets=3,
            subset_k=2,  # subset_k=2 but stored under key 3
            mean_over_subsets=SUBSET_K2_MEAN,
            bootstrap_mean_method=None,
            bootstrap_ci_of_mean=None,
        )
        with pytest.raises(ValueError, match="subset_k=2, expected 3"):
            MultiKSubsetResult(
                coefficient_name="fleiss_kappa",
                ci_method="percentile",
                balance_profile=bp,
                rater_profile=_RATERS,
                weights_type="identity",
                random_state=42, weight_matrix=None,
                per_k_results={3: result_wrong_k},
                ks=[3],
            )

    def test_error_prefix(self):
        with pytest.raises(ValueError, match=r"\[MultiKSubsetResult\] Error"):
            MultiKSubsetResult(**_multi_k_kwargs(ks=[]))


class TestMultiKSubsetResultContainerProtocol:
    """__getitem__, __len__, __iter__."""

    def test_getitem(self):
        r = MultiKSubsetResult(**_multi_k_kwargs())
        assert r[2].subset_k == 2
        assert r[3].subset_k == 3

    def test_getitem_missing_key(self):
        r = MultiKSubsetResult(**_multi_k_kwargs())
        with pytest.raises(KeyError, match="k=5 not in results"):
            r[5]

    def test_len(self):
        r = MultiKSubsetResult(**_multi_k_kwargs())
        assert len(r) == 2

    def test_iter(self):
        r = MultiKSubsetResult(**_multi_k_kwargs())
        assert list(r) == [2, 3]


class TestMultiKSubsetResultStr:
    """__str__ output."""

    def test_basic(self):
        s = str(MultiKSubsetResult(**_multi_k_kwargs()))
        assert s.startswith("Subsets, Fleiss' κ:")
        assert "k=2   3 subsets   mean 0.500" in s
        assert "k=3   1 subset    mean 0.550" in s
        assert "no interval for the mean" in s

    def test_with_bootstrap(self):
        """Bootstrap CI shown per k when available."""
        bp = _bp()
        boot_dist = np.array([0.48, 0.50, 0.52])
        result_k2 = SubsetPermutationResult(
            coefficient_name="fleiss_kappa",
            ci_method="percentile",
            balance_profile=bp,
            rater_profile=_RATERS,
            weights_type="identity",
            random_state=42, weight_matrix=None,
            subset_results={
                (0, 1): _unit(0.6, "fleiss_kappa", ci=_ci(0.50, 0.70)),
                (0, 2): _unit(0.4, "fleiss_kappa", ci=_ci(0.30, 0.50)),
                (1, 2): _unit(0.5, "fleiss_kappa", ci=_ci(0.40, 0.60)),
            },
            n_subsets=3,
            subset_k=2,
            mean_over_subsets=SUBSET_K2_MEAN,
            bootstrap_mean_method="correlated",
            bootstrap_ci_of_mean=_ci(0.45, 0.55, n_resamples=3),

        )
        result_k3 = SubsetPermutationResult(
            coefficient_name="fleiss_kappa",
            ci_method="percentile",
            balance_profile=bp,
            rater_profile=_RATERS,
            weights_type="identity",
            random_state=42, weight_matrix=None,
            subset_results=_units(SUBSETS_K3, "fleiss_kappa"),
            n_subsets=1,
            subset_k=3,
            mean_over_subsets=SUBSET_K3_MEAN,
            bootstrap_mean_method=None,
            bootstrap_ci_of_mean=None,
        )
        r = MultiKSubsetResult(
            coefficient_name="fleiss_kappa",
            ci_method="percentile",
            balance_profile=bp,
            rater_profile=_RATERS,
            weights_type="identity",
            random_state=42, weight_matrix=None,
            per_k_results={2: result_k2, 3: result_k3},
            ks=[2, 3],
        )
        s = str(r)
        assert "mean 0.500   [0.450, 0.550]" in s
        assert "intervals: 95% CI, method: percentile, n=3, correlated bootstrap, seed 42" in s
        # k=3 has no bootstrap of the mean, so its line ends at the mean
        assert any(line.rstrip().endswith("mean 0.550") for line in s.splitlines())

    def test_undefined_interval_is_named_not_omitted(self):
        """A k that bootstrapped and got nothing must not print like a k
        that was never bootstrapped at all."""
        bp = _bp()
        result_k2 = SubsetPermutationResult(**_subset_kwargs(
            balance_profile=bp,
            bootstrap_mean_method="correlated",
            bootstrap_ci_of_mean=_undefined_ci(method_intended="percentile"),

        ))
        r = MultiKSubsetResult(
            coefficient_name="fleiss_kappa",
            ci_method="percentile",
            balance_profile=bp,
            rater_profile=_RATERS,
            weights_type="identity",
            random_state=42, weight_matrix=None,
            per_k_results={2: result_k2},
            ks=[2],
        )
        assert "no CI: every draw failed" in str(r)

    def test_failed_draws_are_named(self):
        """An interval resting on a fraction of its draws says so."""
        bp = _bp()
        result_k2 = SubsetPermutationResult(**_subset_kwargs(
            balance_profile=bp,
            bootstrap_mean_method="correlated",
            bootstrap_ci_of_mean=_ci(0.45, 0.55, n_failed=312),

        ))
        r = MultiKSubsetResult(
            coefficient_name="fleiss_kappa",
            ci_method="percentile",
            balance_profile=bp,
            rater_profile=_RATERS,
            weights_type="identity",
            random_state=42, weight_matrix=None,
            per_k_results={2: result_k2},
            ks=[2],
        )
        assert "312 failed" in str(r)


class TestMultiKSubsetResultSummary:
    """summary() returns per-k summaries."""

    def test_basic(self):
        d = MultiKSubsetResult(**_multi_k_kwargs()).summary()
        assert d["coefficient_name"] == "fleiss_kappa"
        assert d["ci_method"] == "percentile"
        assert d["ks"] == [2, 3]
        assert 2 in d["per_k"]
        assert 3 in d["per_k"]
        assert d["per_k"][2]["subset_k"] == 2
        assert d["per_k"][3]["subset_k"] == 3

    def test_inherits_balance(self):
        d = MultiKSubsetResult(**_multi_k_kwargs()).summary()
        assert isinstance(d["balance"], dict)


# ============================================================================ #
#                           FleissKappaResult                                  #
# ============================================================================ #


class TestFleissKappaResult:
    """Fleiss' kappa: ci_method includes parametric_null, weights_type, is_exact."""

    def test_valid_construction(self):
        r = FleissKappaResult(
            point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_pooled(0.6),
        )
        assert r.point_estimate == 0.6
        assert r.ci_method == "bca"
        assert r.weights_type == "identity"

    def test_is_point_estimate_result(self):
        """FleissKappaResult inherits from PointEstimateResult."""
        r = FleissKappaResult(
            point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_pooled(0.6),
        )
        assert isinstance(r, PointEstimateResult)

    def test_balance_profile_required(self):
        with pytest.raises(ValueError, match="balance_profile must not be None"):
            FleissKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=None,
                ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
                **_pooled(0.6),
            )

    def test_ci_method_parametric_null_allowed(self):
        r = FleissKappaResult(
            point_estimate=0.6, confidence_interval=_ci_around(0.6, "parametric_null"), balance_profile=_bp(),
            ci_method="parametric_null", weights_type="identity", random_state=None, weight_matrix=None,
            **_pooled(0.6),
        )
        assert r.ci_method == "parametric_null"

    def test_ci_method_not_str(self):
        with pytest.raises(TypeError, match="ci_method must be str"):
            FleissKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, 42), balance_profile=_bp(),
                ci_method=42, weights_type="identity", random_state=42, weight_matrix=None,
                **_pooled(0.6),
            )

    def test_ci_method_invalid(self):
        with pytest.raises(ValueError, match="ci_method must be"):
            FleissKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, "invalid"), balance_profile=_bp(),
                ci_method="invalid", weights_type="identity", random_state=42, weight_matrix=None,
                **_pooled(0.6),
            )

    @pytest.mark.parametrize("wt", ["identity", "linear", "quadratic", "custom"])
    def test_valid_weights_types(self, wt):
        r = FleissKappaResult(
            point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for(wt), ci_method="bca", weights_type=wt,
            **_pooled(0.6, weighted=wt != "identity"),
        )
        assert r.weights_type == wt

    def test_weights_type_not_str(self):
        with pytest.raises(TypeError, match="weights_type must be str"):
            FleissKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for(42), ci_method="bca", weights_type=42,
                **_pooled(0.6),
            )

    def test_weights_type_invalid(self):
        with pytest.raises(ValueError, match="weights_type must be"):
            FleissKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for("ordinal"),
                ci_method="bca", weights_type="ordinal",
                **_pooled(0.6),
            )

    def test_is_exact_balanced(self):
        r = FleissKappaResult(
            point_estimate=0.6, confidence_interval=_ci_around(0.6), balance_profile=_bp(),
            ci_method="percentile", weights_type="identity", random_state=42, weight_matrix=None,
            **_pooled(0.6),
        )
        assert r.is_exact is True

    def test_is_exact_unbalanced(self):
        r = FleissKappaResult(
            point_estimate=0.6, confidence_interval=_ci_around(0.6), balance_profile=_unbalanced_bp(),
            ci_method="percentile", weights_type="identity", random_state=42, weight_matrix=None,
            **_pooled(0.6),
        )
        assert r.is_exact is False

    def test_str_balanced_unweighted(self):
        s = str(FleissKappaResult(
            point_estimate=0.523, confidence_interval=_ci_around(0.523, "bca"), balance_profile=_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_pooled(0.523),
        ))
        assert "Fleiss' κ" in s
        assert "unweighted" in s
        assert "exact formula" in s

    def test_str_unbalanced_weighted(self):
        s = str(FleissKappaResult(
            point_estimate=0.523, confidence_interval=_ci_around(0.523, "bca"), balance_profile=_unbalanced_bp(), random_state=42, weight_matrix=_matrix_for("linear"),
            ci_method="bca", weights_type="linear",
            **_pooled(0.523, weighted=True),
        ))
        assert "linear weights" in s
        assert "approximation (unbalanced data: each subject weighted equally)" in s

    def test_summary_keys(self):
        d = FleissKappaResult(
            point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_pooled(0.6),
        ).summary()
        assert d["is_exact"] is True
        assert d["ci_method"] == "bca"
        assert d["weights_type"] == "identity"
        assert "balance" in d

    def test_error_prefix(self):
        with pytest.raises(ValueError, match=r"\[FleissKappaResult\] Error"):
            FleissKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=None,
                ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
                **_pooled(0.6),
            )

    def test_parent_error_chaining(self):
        """Parent TypeError wrapped with Fleiss prefix."""
        with pytest.raises(TypeError, match=r"\[FleissKappaResult\] Error"):
            FleissKappaResult(
                point_estimate="bad", confidence_interval=_ci(), balance_profile=_bp(),
                ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
                **_pooled(0.6),
            )


class TestFleissKappaResultParts:
    """Po and Pe always there, weighted as the result is, Pe from the profile."""

    def _result(self, weights_type="identity", **fields):
        kwargs = dict(_pooled(0.6, weighted=weights_type != "identity"), **fields)
        return FleissKappaResult(
            point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for(weights_type), ci_method="bca", weights_type=weights_type,
            **kwargs,
        )

    def test_parts_not_computed_refused(self):
        with pytest.raises(TypeError, match=r"parts must be agreement parts \(Po and Pe\)"):
            self._result(parts=NotComputed(reason="no reason"))

    def test_disagreement_parts_refused(self):
        with pytest.raises(TypeError, match="parts must be agreement parts"):
            self._result(parts=AgreementParts(observed=0.2, chance=0.5, kind="disagreement", weighted=False))

    def test_weighted_parts_on_unweighted_result_refused(self):
        parts = _pooled(0.6, weighted=True)["parts"]
        with pytest.raises(ValueError, match="parts.weighted is True but weights_type is 'identity'"):
            self._result(parts=parts)

    def test_unweighted_parts_on_weighted_result_refused(self):
        parts = _pooled(0.6)["parts"]
        with pytest.raises(ValueError, match="parts.weighted is False but weights_type is 'linear'"):
            self._result(weights_type="linear", parts=parts)

    def test_computed_kappa_max_refused(self):
        with pytest.raises(TypeError, match="kappa_max must be NotComputed for Fleiss' kappa"):
            self._result(kappa_max=1.0)

    def test_pe_from_other_data_refused(self):
        """Parts that rebuild the point, but not from the profile's shares."""
        other = AgreementParts(observed=0.8, chance=0.5, kind="agreement", weighted=False)
        with pytest.raises(ValueError, match="describe different data"):
            self._result(parts=other)

    def test_weighted_pe_not_checked_against_shares(self):
        """Weighted Pe is p W p, which needs the weights; not checked here."""
        weighted = AgreementParts(observed=0.8, chance=0.5, kind="agreement", weighted=True)
        assert self._result(weights_type="linear", parts=weighted).parts is weighted


# ============================================================================ #
#                            ScottsPiResult                                    #
# ============================================================================ #


class TestScottsPiResult:
    """Scott's pi: like Fleiss but no weights_type."""

    def test_valid_construction(self):
        r = ScottsPiResult(point_estimate=0.5, confidence_interval=_ci_around(0.5), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_pooled(0.5))
        assert r.point_estimate == 0.5

    def test_balance_profile_required(self):
        with pytest.raises(ValueError, match="balance_profile must not be None"):
            ScottsPiResult(point_estimate=0.5, confidence_interval=_ci_around(0.5, "bca"), balance_profile=None, weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_pooled(0.5))

    def test_ci_method_parametric_null_allowed(self):
        r = ScottsPiResult(point_estimate=0.5, confidence_interval=_ci_around(0.5, "parametric_null"), balance_profile=_bp(), weights_type="identity", random_state=None, weight_matrix=None, ci_method="parametric_null", **_pooled(0.5))
        assert r.ci_method == "parametric_null"

    def test_ci_method_not_str(self):
        with pytest.raises(TypeError, match="ci_method must be str"):
            ScottsPiResult(point_estimate=0.5, confidence_interval=_ci_around(0.5, 42), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method=42, **_pooled(0.5))

    def test_ci_method_invalid(self):
        with pytest.raises(ValueError, match="ci_method must be"):
            ScottsPiResult(point_estimate=0.5, confidence_interval=_ci_around(0.5, "wrong"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="wrong", **_pooled(0.5))

    def test_is_exact_balanced(self):
        assert ScottsPiResult(
            point_estimate=0.5, confidence_interval=_ci_around(0.5, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca",
            **_pooled(0.5),
        ).is_exact is True

    def test_is_exact_unbalanced(self):
        assert ScottsPiResult(
            point_estimate=0.5, confidence_interval=_ci_around(0.5, "bca"), balance_profile=_unbalanced_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca",
            **_pooled(0.5),
        ).is_exact is False

    def test_str_balanced(self):
        s = str(ScottsPiResult(point_estimate=0.5, confidence_interval=_ci_around(0.5, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_pooled(0.5)))
        assert "Scott's π" in s
        assert "exact formula" in s

    def test_str_unbalanced(self):
        s = str(ScottsPiResult(
            point_estimate=0.5, confidence_interval=_ci_around(0.5, "bca"), balance_profile=_unbalanced_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca",
            **_pooled(0.5),
        ))
        assert "approximation (unbalanced data)" in s

    def test_summary_keys(self):
        d = ScottsPiResult(point_estimate=0.5, confidence_interval=_ci_around(0.5, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_pooled(0.5)).summary()
        assert d["is_exact"] is True
        assert d["ci_method"] == "bca"
        # No weighted form, so always recorded as unweighted
        assert d["weights_type"] == "identity"
        assert d["weight_matrix"] is None

    def test_error_prefix(self):
        with pytest.raises(ValueError, match=r"\[ScottsPiResult\] Error"):
            ScottsPiResult(point_estimate=0.5, confidence_interval=_ci_around(0.5, "bca"), balance_profile=None, weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_pooled(0.5))


class TestScottsPiResultParts:
    """Po and Pe always there, unweighted, Pe from the profile."""

    def _result(self, **fields):
        kwargs = dict(_pooled(0.5), **fields)
        return ScottsPiResult(point_estimate=0.5, confidence_interval=_ci_around(0.5, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **kwargs)

    def test_valid(self):
        assert self._result().parts.kind == "agreement"

    def test_parts_not_computed_refused(self):
        with pytest.raises(TypeError, match="parts must be agreement parts"):
            self._result(parts=NotComputed(reason="no reason"))

    def test_weighted_parts_refused(self):
        with pytest.raises(ValueError, match="no weighted form"):
            self._result(parts=_pooled(0.5, weighted=True)["parts"])

    def test_computed_kappa_max_refused(self):
        with pytest.raises(TypeError, match="kappa_max must be NotComputed for Scott's pi"):
            self._result(kappa_max=1.0)

    def test_pe_from_other_data_refused(self):
        other = AgreementParts(observed=0.75, chance=0.5, kind="agreement", weighted=False)
        with pytest.raises(ValueError, match="describe different data"):
            self._result(parts=other)


# ============================================================================ #
#                            GwetsAC1Result                                    #
# ============================================================================ #


class TestGwetsAC1Result:
    """Gwet's AC1: no parametric_null (explicit 'not implemented' rejection)."""

    def test_valid_construction(self):
        r = GwetsAC1Result(point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_gwet(0.7))
        assert r.point_estimate == 0.7

    def test_balance_profile_required(self):
        with pytest.raises(ValueError, match="balance_profile must not be None"):
            GwetsAC1Result(point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=None, weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_gwet(0.7))

    def test_parametric_null_rejected(self):
        """Gwet's AC1 rejects parametric_null, saying the package does not implement one."""
        with pytest.raises(ValueError, match="does not implement a parametric null"):
            GwetsAC1Result(point_estimate=0.7, confidence_interval=_ci_around(0.7, "parametric_null"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="parametric_null", **_gwet(0.7))

    def test_ci_method_not_str(self):
        with pytest.raises(TypeError, match="ci_method must be str"):
            GwetsAC1Result(point_estimate=0.7, confidence_interval=_ci_around(0.7, 42), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method=42, **_gwet(0.7))

    def test_ci_method_invalid(self):
        with pytest.raises(ValueError, match="ci_method must be"):
            GwetsAC1Result(point_estimate=0.7, confidence_interval=_ci_around(0.7, "invalid"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="invalid", **_gwet(0.7))

    def test_is_exact_balanced(self):
        assert GwetsAC1Result(
            point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca",
            **_gwet(0.7),
        ).is_exact is True

    def test_is_exact_unbalanced(self):
        assert GwetsAC1Result(
            point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_unbalanced_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca",
            **_gwet(0.7),
        ).is_exact is False

    def test_str_balanced(self):
        s = str(GwetsAC1Result(point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_gwet(0.7)))
        assert "Gwet's AC1" in s
        assert "exact formula" in s

    def test_str_unbalanced_names_gwets_formula(self):
        """Unbalanced AC1 is Gwet's own formula for missing ratings, not an approximation."""
        s = str(GwetsAC1Result(
            point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_unbalanced_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_gwet(0.7),
        ))
        assert "unbalanced data: Gwet (2016) formula for missing ratings" in s
        assert "approximation" not in s

    def test_summary_keys(self):
        d = GwetsAC1Result(point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_gwet(0.7)).summary()
        assert d["is_exact"] is True
        assert d["ci_method"] == "bca"
        assert d["weights_type"] == "identity"
        assert d["weight_matrix"] is None

    def test_str_weighted_says_ac2(self):
        """The printed name stays Gwet's AC1; the data line says the weighting and AC2."""
        w = [[1.0, 0.5, 0.0], [0.5, 1.0, 0.5], [0.0, 0.5, 1.0]]
        shares = list(_PROFILE.prevalence.values())
        pe = sum(p * (1 - p) for p in shares) / (len(shares) - 1) * 5 / 3   # T_w = 5
        s = str(GwetsAC1Result(
            point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), ci_method="bca", weights_type="linear",
            random_state=42, weight_matrix=w, **_fields(0.7, pe, weighted=True),
        ))
        assert "Gwet's AC1" in s
        assert "linear weights (AC2)" in s

    def test_weights_type_invalid(self):
        with pytest.raises(ValueError, match="weights_type must be one of"):
            GwetsAC1Result(point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), weights_type="cubic", random_state=42, weight_matrix=None, ci_method="bca",
                           **_gwet(0.7))

    def test_weight_matrix_with_identity_refused(self):
        with pytest.raises(ValueError, match="weight_matrix must be None"):
            GwetsAC1Result(point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), ci_method="bca",
                           weights_type="identity", random_state=42, weight_matrix=[[1.0, 0.0], [0.0, 1.0]], **_gwet(0.7))

    def test_error_prefix(self):
        with pytest.raises(ValueError, match=r"\[GwetsAC1Result\] Error"):
            GwetsAC1Result(point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=None, weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_gwet(0.7))


class TestGwetsAC1ResultParts:
    """Po and Pe always there, unweighted, Pe from the profile's shares."""

    def _result(self, **fields):
        kwargs = {**_gwet(0.7), "weights_type": "identity", "weight_matrix": None, "random_state": 42, **fields}
        return GwetsAC1Result(point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), ci_method="bca", **kwargs)

    def test_valid(self):
        assert self._result().parts.reproduces(0.7)

    def test_parts_not_computed_refused(self):
        with pytest.raises(TypeError, match="parts must be agreement parts"):
            self._result(parts=NotComputed(reason="no reason"))

    def test_weighted_parts_on_unweighted_result_refused(self):
        weighted = _fields(0.7, _gwet(0.7)["parts"].chance, weighted=True)["parts"]
        with pytest.raises(ValueError, match="parts.weighted is True but weights_type is 'identity'"):
            self._result(parts=weighted)

    def test_weighted_pe_is_scaled_by_sum_of_weights(self):
        """AC2: Pe is the AC1 term times T_w / K; anything else is refused."""
        w = [[1.0, 0.5, 0.0], [0.5, 1.0, 0.5], [0.0, 0.5, 1.0]]   # T_w = 5
        ac1_pe = _gwet(0.7)["parts"].chance
        ok = self._result(weights_type="linear", random_state=42, weight_matrix=w,
                          parts=_fields(0.7, ac1_pe * 5 / 3, weighted=True)["parts"])
        assert ok.parts.reproduces(0.7)
        with pytest.raises(ValueError, match="describe different data"):
            self._result(weights_type="linear", random_state=42, weight_matrix=w,
                         parts=_fields(0.7, ac1_pe, weighted=True)["parts"])

    def test_computed_kappa_max_refused(self):
        with pytest.raises(TypeError, match="kappa_max must be NotComputed for Gwet's AC1"):
            self._result(kappa_max=1.0)

    def test_fleiss_pe_refused(self):
        """Same data, the wrong chance term: Fleiss' Pe in an AC1 result."""
        with pytest.raises(ValueError, match="describe different data"):
            self._result(parts=_pooled(0.7)["parts"])


# ============================================================================ #
#                         BrennanPredigerResult                                #
# ============================================================================ #


class TestBrennanPredigerResult:
    """Brennan-Prediger: percentile/bca only, has weights_type."""

    def test_valid_construction(self):
        r = BrennanPredigerResult(
            point_estimate=0.8, confidence_interval=_ci_around(0.8), balance_profile=_bp(),
            ci_method="percentile", weights_type="identity", random_state=42, weight_matrix=None,
            **_uniform(0.8),
        )
        assert r.point_estimate == 0.8
        assert r.weights_type == "identity"

    def test_balance_profile_required(self):
        with pytest.raises(ValueError, match="balance_profile must not be None"):
            BrennanPredigerResult(
                point_estimate=0.8, confidence_interval=_ci_around(0.8, "bca"), balance_profile=None,
                ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
                **_uniform(0.8),
            )

    def test_parametric_null_not_allowed(self):
        with pytest.raises(ValueError, match="ci_method must be"):
            BrennanPredigerResult(
                point_estimate=0.8, confidence_interval=_ci_around(0.8, "parametric_null"), balance_profile=_bp(),
                ci_method="parametric_null", weights_type="identity", random_state=42, weight_matrix=None,
                **_uniform(0.8),
            )

    def test_ci_method_not_str(self):
        with pytest.raises(TypeError, match="ci_method must be str"):
            BrennanPredigerResult(
                point_estimate=0.8, confidence_interval=_ci_around(0.8, 42), balance_profile=_bp(),
                ci_method=42, weights_type="identity", random_state=42, weight_matrix=None,
                **_uniform(0.8),
            )

    @pytest.mark.parametrize("wt", ["identity", "linear", "quadratic", "custom"])
    def test_valid_weights_types(self, wt):
        r = BrennanPredigerResult(
            point_estimate=0.8, confidence_interval=_ci_around(0.8, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for(wt), ci_method="bca", weights_type=wt,
            **_uniform(0.8, weighted=wt != "identity"),
        )
        assert r.weights_type == wt

    def test_weights_type_not_str(self):
        with pytest.raises(TypeError, match="weights_type must be str"):
            BrennanPredigerResult(
                point_estimate=0.8, confidence_interval=_ci_around(0.8, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for(42), ci_method="bca", weights_type=42,
                **_uniform(0.8),
            )

    def test_weights_type_invalid(self):
        with pytest.raises(ValueError, match="weights_type must be"):
            BrennanPredigerResult(
                point_estimate=0.8, confidence_interval=_ci_around(0.8, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for("ordinal"),
                ci_method="bca", weights_type="ordinal",
                **_uniform(0.8),
            )

    def test_is_exact_balanced(self):
        assert BrennanPredigerResult(
            point_estimate=0.8, confidence_interval=_ci_around(0.8, "bca"), balance_profile=_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_uniform(0.8),
        ).is_exact is True

    def test_is_exact_unbalanced(self):
        assert BrennanPredigerResult(
            point_estimate=0.8, confidence_interval=_ci_around(0.8, "bca"), balance_profile=_unbalanced_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_uniform(0.8),
        ).is_exact is False

    def test_str_balanced_unweighted(self):
        s = str(BrennanPredigerResult(
            point_estimate=0.835, confidence_interval=_ci_around(0.835, "bca"), balance_profile=_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_uniform(0.835),
        ))
        assert "Brennan-Prediger" in s
        assert "unweighted" in s
        assert "exact formula" in s

    def test_str_unbalanced_names_gwets_formula(self):
        """Unbalanced Brennan-Prediger is Gwet's formula for missing ratings."""
        s = str(BrennanPredigerResult(
            point_estimate=0.835, confidence_interval=_ci_around(0.835, "bca"), balance_profile=_unbalanced_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_uniform(0.835),
        ))
        assert "unbalanced data: Gwet (2016) formula for missing ratings" in s
        assert "approximation" not in s

    def test_summary_keys(self):
        d = BrennanPredigerResult(
            point_estimate=0.8, confidence_interval=_ci_around(0.8, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for("linear"),
            ci_method="bca", weights_type="linear",
            **_uniform(0.8, weighted=True),
        ).summary()
        assert d["is_exact"] is True
        assert d["ci_method"] == "bca"
        assert d["weights_type"] == "linear"

    def test_error_prefix(self):
        with pytest.raises(
            ValueError, match=r"\[BrennanPredigerResult\] Error"
        ):
            BrennanPredigerResult(
                point_estimate=0.8, confidence_interval=_ci_around(0.8, "bca"), balance_profile=None,
                ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
                **_uniform(0.8),
            )


class TestBrennanPredigerResultParts:
    """Po and Pe always there, weighted as the result is, Pe from K."""

    def _result(self, weights_type="identity", weight_matrix=None, **fields):
        kwargs = dict(_uniform(0.8, weighted=weights_type != "identity"), **fields)
        return BrennanPredigerResult(
            point_estimate=0.8, confidence_interval=_ci_around(0.8, "bca"), balance_profile=_bp(), ci_method="bca",
            weights_type=weights_type, random_state=42, weight_matrix=weight_matrix, **kwargs,
        )

    def test_valid(self):
        assert self._result().parts.chance == pytest.approx(1 / 3)

    def test_parts_not_computed_refused(self):
        with pytest.raises(TypeError, match="parts must be agreement parts"):
            self._result(parts=NotComputed(reason="no reason"))

    def test_weighted_parts_on_unweighted_result_refused(self):
        with pytest.raises(ValueError, match="parts.weighted is True but weights_type is 'identity'"):
            self._result(parts=_uniform(0.8, weighted=True)["parts"])

    def test_computed_kappa_max_refused(self):
        with pytest.raises(TypeError, match="kappa_max must be NotComputed for Brennan-Prediger"):
            self._result(kappa_max=1.0)

    def test_pe_for_other_k_refused(self):
        """1/2 is Pe for two categories; the profile has three."""
        with pytest.raises(ValueError, match=r"1/K with K = 3 is 0.333333"):
            self._result(parts=_fields(0.8, 0.5)["parts"])

    def test_weighted_pe_is_sum_of_weights_over_k_squared(self):
        w = [[1.0, 0.5, 0.0], [0.5, 1.0, 0.5], [0.0, 0.5, 1.0]]
        pe = sum(map(sum, w)) / 9
        r = self._result("linear", w, parts=_fields(0.8, pe, weighted=True)["parts"])
        assert r.parts.chance == pytest.approx(5 / 9)
        with pytest.raises(ValueError, match=r"sum\(W\)/K\^2 is 0.555556"):
            self._result("linear", w, parts=_fields(0.8, 1 / 3, weighted=True)["parts"])

    def test_weight_matrix_for_other_k_refused(self):
        w = [[1.0, 0.5], [0.5, 1.0]]
        with pytest.raises(ValueError, match="weight_matrix is 2x2 but the agreement profile has 3"):
            self._result("linear", w)


# ============================================================================ #
#                        KrippendorffAlphaResult                               #
# ============================================================================ #


class TestKrippendorffAlphaResult:
    """Krippendorff's alpha: is_exact always True, has weights_type."""

    def test_valid_construction(self):
        r = KrippendorffAlphaResult(
            point_estimate=0.65, confidence_interval=_ci_around(0.65, "bca"), balance_profile=_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_alpha(0.65),
        )
        assert r.point_estimate == 0.65
        assert r.weights_type == "identity"

    def test_balance_profile_required(self):
        with pytest.raises(ValueError, match="balance_profile must not be None"):
            KrippendorffAlphaResult(
                point_estimate=0.65, confidence_interval=_ci_around(0.65, "bca"), balance_profile=None,
                ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
                **_alpha(0.65),
            )

    def test_parametric_null_not_allowed(self):
        with pytest.raises(ValueError, match="ci_method must be"):
            KrippendorffAlphaResult(
                point_estimate=0.65, confidence_interval=_ci_around(0.65, "parametric_null"), balance_profile=_bp(),
                ci_method="parametric_null", weights_type="identity", random_state=42, weight_matrix=None,
                **_alpha(0.65),
            )

    def test_ci_method_not_str(self):
        with pytest.raises(TypeError, match="ci_method must be str"):
            KrippendorffAlphaResult(
                point_estimate=0.65, confidence_interval=_ci_around(0.65, 42), balance_profile=_bp(),
                ci_method=42, weights_type="identity", random_state=42, weight_matrix=None,
                **_alpha(0.65),
            )

    @pytest.mark.parametrize("wt", ["identity", "linear", "quadratic", "custom"])
    def test_valid_weights_types(self, wt):
        r = KrippendorffAlphaResult(
            point_estimate=0.65, confidence_interval=_ci_around(0.65, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for(wt), ci_method="bca", weights_type=wt,
            **_alpha(0.65, weighted=wt != "identity"),
        )
        assert r.weights_type == wt

    def test_weights_type_not_str(self):
        with pytest.raises(TypeError, match="weights_type must be str"):
            KrippendorffAlphaResult(
                point_estimate=0.65, confidence_interval=_ci_around(0.65, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for(42), ci_method="bca", weights_type=42,
                **_alpha(0.65),
            )

    def test_weights_type_invalid(self):
        with pytest.raises(ValueError, match="weights_type must be"):
            KrippendorffAlphaResult(
                point_estimate=0.65, confidence_interval=_ci_around(0.65, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for("ordinal"),
                ci_method="bca", weights_type="ordinal",
                **_alpha(0.65),
            )

    def test_is_exact_always_true_balanced(self):
        """Alpha is always exact, even when balanced."""
        assert KrippendorffAlphaResult(
            point_estimate=0.65, confidence_interval=_ci_around(0.65, "bca"), balance_profile=_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_alpha(0.65),
        ).is_exact is True

    def test_is_exact_always_true_unbalanced(self):
        """Alpha handles unbalanced data natively -- still exact."""
        assert KrippendorffAlphaResult(
            point_estimate=0.65, confidence_interval=_ci_around(0.65, "bca"), balance_profile=_unbalanced_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_alpha(0.65),
        ).is_exact is True

    def test_str_balanced(self):
        s = str(KrippendorffAlphaResult(
            point_estimate=0.625, confidence_interval=_ci_around(0.625, "bca"), balance_profile=_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_alpha(0.625),
        ))
        assert s.startswith("Krippendorff's α = 0.625")
        assert "exact formula" in s
        # Balanced: no "(unbalanced data)" suffix
        assert "unbalanced" not in s

    def test_str_unbalanced(self):
        """Unbalanced shows 'exact formula (unbalanced data)' -- NOT 'approximation'."""
        s = str(KrippendorffAlphaResult(
            point_estimate=0.625, confidence_interval=_ci_around(0.625, "bca"), balance_profile=_unbalanced_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_alpha(0.625),
        ))
        assert "exact formula (unbalanced data)" in s

    def test_str_says_subjects_resampled(self):
        """Its interval resamples subjects, not Krippendorff's pairs; the data line says so."""
        s = str(KrippendorffAlphaResult(
            point_estimate=0.625, confidence_interval=_ci_around(0.625, "bca"), balance_profile=_bp(),
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_alpha(0.625),
        ))
        assert s.splitlines()[-1].endswith("exact formula; subjects resampled, not pairs; seed 42")

    def test_summary_keys(self):
        d = KrippendorffAlphaResult(
            point_estimate=0.65, confidence_interval=_ci_around(0.65, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for("quadratic"),
            ci_method="bca", weights_type="quadratic",
            **_alpha(0.65, weighted=True),
        ).summary()
        assert d["is_exact"] is True
        assert d["ci_method"] == "bca"
        assert d["weights_type"] == "quadratic"

    def test_error_prefix(self):
        with pytest.raises(
            ValueError, match=r"\[KrippendorffAlphaResult\] Error"
        ):
            KrippendorffAlphaResult(
                point_estimate=0.65, confidence_interval=_ci_around(0.65, "bca"), balance_profile=None,
                ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
                **_alpha(0.65),
            )


class TestKrippendorffAlphaResultParts:
    """Do and De always there, weighted as the result is."""

    def _result(self, weights_type="identity", **fields):
        kwargs = dict(_alpha(0.65, weighted=weights_type != "identity"), **fields)
        return KrippendorffAlphaResult(
            point_estimate=0.65, confidence_interval=_ci_around(0.65, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for(weights_type), ci_method="bca", weights_type=weights_type,
            **kwargs,
        )

    def test_valid(self):
        assert self._result().parts.kind == "disagreement"

    def test_agreement_parts_refused(self):
        """Po and Pe that happen to rebuild alpha are still the wrong terms."""
        with pytest.raises(TypeError, match=r"disagreement parts \(Do and De\)"):
            self._result(parts=_fields(0.65, 0.5)["parts"])

    def test_parts_not_computed_refused(self):
        with pytest.raises(TypeError, match="disagreement parts"):
            self._result(parts=NotComputed(reason="no reason"))

    def test_unweighted_parts_on_weighted_result_refused(self):
        with pytest.raises(ValueError, match="parts.weighted is False but weights_type is 'quadratic'"):
            self._result("quadratic", parts=_alpha(0.65)["parts"])

    def test_computed_kappa_max_refused(self):
        with pytest.raises(TypeError, match="kappa_max must be NotComputed for Krippendorff's alpha"):
            self._result(kappa_max=1.0)

    def test_parts_that_do_not_rebuild_alpha_refused(self):
        with pytest.raises(ValueError, match="make 0.600000, but the point estimate is 0.650000"):
            self._result(parts=_alpha(0.6)["parts"])


# ============================================================================ #
#                       IndividualMarginalResult                               #
# ============================================================================ #


class TestIndividualMarginalResult:
    """Base for Cohen and Conger: balance_profile and n_raters must not be None."""

    def test_valid_construction(self):
        bp = _bp()
        r = IndividualMarginalResult(point_estimate=0.6, confidence_interval=_ci_around(0.6), balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_PANEL_NOT_UNDER_TEST)
        assert r.point_estimate == 0.6
        assert r.balance_profile is bp

    def test_is_point_estimate_result(self):
        r = IndividualMarginalResult(point_estimate=0.6, confidence_interval=_ci_around(0.6), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_PANEL_NOT_UNDER_TEST)
        assert isinstance(r, PointEstimateResult)

    def test_balance_profile_none_rejected(self):
        with pytest.raises(ValueError, match="balance_profile must not be None"):
            IndividualMarginalResult(point_estimate=0.6, confidence_interval=_ci_around(0.6), balance_profile=None, weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_PANEL_NOT_UNDER_TEST)

    def test_error_prefix(self):
        with pytest.raises(
            ValueError, match=r"\[IndividualMarginalResult\] Error"
        ):
            IndividualMarginalResult(point_estimate=0.6, confidence_interval=_ci_around(0.6), balance_profile=None, weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_PANEL_NOT_UNDER_TEST)

    def test_parent_validation_propagated(self):
        """Point type error wraps with IndividualMarginalResult prefix."""
        with pytest.raises(
            TypeError, match=r"\[IndividualMarginalResult\] Error"
        ):
            IndividualMarginalResult(point_estimate="bad", confidence_interval=_ci(), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_PANEL_NOT_UNDER_TEST)


class TestIndividualMarginalResultProfile:
    """These coefficients need each rater's marginals, one row per rater."""

    def test_rater_count_must_match(self):
        """Two raters' marginals for three raters: the names check refuses it."""
        fields = dict(_NOT_UNDER_TEST, agreement_profile=_PAIR, rater_profile=_raters(3))
        with pytest.raises(ValueError, match="the agreement profile's raters are"):
            IndividualMarginalResult(point_estimate=0.6, confidence_interval=_ci_around(0.6), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **fields)

    def test_light_is_individual_marginal(self):
        """Light sits under IndividualMarginalResult, as its analyzer does."""
        assert issubclass(LightKappaResult, IndividualMarginalResult)


# ============================================================================ #
#                           CohenKappaResult                                   #
# ============================================================================ #


class TestCohenKappaResult:
    """Cohen's kappa: inherits IndividualMarginalResult, has weights_type."""

    def test_valid_construction(self):
        bp = _bp()
        r = CohenKappaResult(
            point_estimate=0.7, confidence_interval=_ci_around(0.7), balance_profile=bp,
            ci_method="percentile", weights_type="identity", random_state=42, weight_matrix=None,
            **_cohen(0.7),
        )
        assert r.point_estimate == 0.7
        assert r.weights_type == "identity"

    def test_is_individual_marginal_result(self):
        """Cohen inherits from IndividualMarginalResult (not PointEstimateResult directly)."""
        bp = _bp()
        r = CohenKappaResult(
            point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=bp,
            ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
            **_cohen(0.7),
        )
        assert isinstance(r, IndividualMarginalResult)
        assert isinstance(r, PointEstimateResult)

    def test_balance_profile_none_rejected(self):
        """Inherited from IndividualMarginalResult."""
        with pytest.raises(ValueError, match="balance_profile must not be None"):
            CohenKappaResult(
                point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=None,
                ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
                **_cohen(0.7),
            )

    def test_parametric_null_allowed(self):
        bp = _bp()
        r = CohenKappaResult(
            point_estimate=0.7, confidence_interval=_ci_around(0.7, "parametric_null"), balance_profile=bp,
            ci_method="parametric_null", weights_type="identity", random_state=None, weight_matrix=None,
            **_cohen(0.7),
        )
        assert r.ci_method == "parametric_null"

    def test_ci_method_not_str(self):
        with pytest.raises(TypeError, match="ci_method must be str"):
            CohenKappaResult(
                point_estimate=0.7, confidence_interval=_ci_around(0.7, 42), balance_profile=_bp(),
                ci_method=42, weights_type="identity", random_state=42, weight_matrix=None,
                **_cohen(0.7),
            )

    def test_ci_method_invalid(self):
        with pytest.raises(ValueError, match="ci_method must be"):
            CohenKappaResult(
                point_estimate=0.7, confidence_interval=_ci_around(0.7, "invalid"), balance_profile=_bp(),
                ci_method="invalid", weights_type="identity", random_state=42, weight_matrix=None,
                **_cohen(0.7),
            )

    @pytest.mark.parametrize("wt", ["identity", "linear", "quadratic", "custom"])
    def test_valid_weights_types(self, wt):
        bp = _bp()
        r = CohenKappaResult(
            point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=bp, random_state=42, weight_matrix=_matrix_for(wt), ci_method="bca", weights_type=wt,
            **_cohen(0.7, weighted=wt != "identity"),
        )
        assert r.weights_type == wt

    def test_weights_type_not_str(self):
        with pytest.raises(TypeError, match="weights_type must be str"):
            CohenKappaResult(
                point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for(42),
                ci_method="bca", weights_type=42,
                **_cohen(0.7),
            )

    def test_weights_type_invalid(self):
        with pytest.raises(ValueError, match="weights_type must be"):
            CohenKappaResult(
                point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), random_state=42, weight_matrix=_matrix_for("ordinal"),
                ci_method="bca", weights_type="ordinal",
                **_cohen(0.7),
            )

    def test_str_unweighted(self):
        bp = _bp()
        s = str(CohenKappaResult(
            point_estimate=0.723, confidence_interval=_ci_around(0.723), balance_profile=bp,
            ci_method="percentile", weights_type="identity", random_state=42, weight_matrix=None,
            **_cohen(0.723),
        ))
        assert "Cohen's κ" in s
        assert "unweighted" in s

    def test_str_weighted(self):
        bp = _bp()
        s = str(CohenKappaResult(
            point_estimate=0.723, confidence_interval=_ci_around(0.723, "bca"), balance_profile=bp, random_state=42, weight_matrix=_matrix_for("quadratic"),
            ci_method="bca", weights_type="quadratic",
            **_cohen(0.723, weighted=True),
        ))
        assert "quadratic weights" in s

    def test_summary_keys(self):
        bp = _bp()
        d = CohenKappaResult(
            point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=bp, random_state=42, weight_matrix=_matrix_for("linear"),
            ci_method="bca", weights_type="linear",
            **_cohen(0.7, weighted=True),
        ).summary()
        assert d["ci_method"] == "bca"
        assert d["weights_type"] == "linear"
        # Cohen has no is_exact
        assert "is_exact" not in d

    def test_error_prefix(self):
        """Cohen's own prefix wraps parent errors."""
        with pytest.raises(ValueError, match=r"\[CohenKappaResult\] Error"):
            CohenKappaResult(
                point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=None,
                ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
                **_cohen(0.7),
            )


class TestCohenKappaResultParts:
    """Po, Pe and kappa_max checked against the two raters' marginals."""

    def _result(self, point=0.7, weights_type="identity", weight_matrix=None, **fields):
        kwargs = dict(_cohen(point, weighted=weights_type != "identity"), **fields)
        return CohenKappaResult(
            point_estimate=point, confidence_interval=_ci_around(point, "bca"), balance_profile=_bp(), ci_method="bca",
            weights_type=weights_type, random_state=42, weight_matrix=weight_matrix, **kwargs,
        )

    def test_valid(self):
        r = self._result()
        assert r.kappa_max == 1.0
        assert r.parts.chance == pytest.approx(0.375)

    def test_three_raters_refused(self):
        with pytest.raises(ValueError, match="one pair of raters, got 3"):
            CohenKappaResult(
                point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), ci_method="bca",
                weights_type="identity", random_state=42, weight_matrix=None,
                **dict(_cohen(0.7), agreement_profile=_PANEL, rater_profile=_raters(3)),
            )

    def test_kappa_max_not_computed_refused(self):
        with pytest.raises(TypeError, match="kappa_max must be computed for Cohen's kappa"):
            self._result(kappa_max=NotComputed(reason="no reason"))

    def test_kappa_max_the_marginals_do_not_give_refused(self):
        with pytest.raises(ValueError, match="kappa_max is 0.900000, but the raters' marginals allow 1.000000"):
            self._result(kappa_max=0.9)

    def test_kappa_above_its_ceiling_refused(self):
        with pytest.raises(ValueError, match="exceeds kappa_max"):
            self._result(kappa_max=0.6)

    def test_pe_from_other_data_refused(self):
        with pytest.raises(ValueError, match="describe different data"):
            self._result(parts=_fields(0.7, 0.5)["parts"])

    def test_weighted_pe_is_p_a_w_p_b(self):
        w = [[1.0, 0.5, 0.0], [0.5, 1.0, 0.5], [0.0, 0.5, 1.0]]
        p_a, p_b = _marginals(_PAIR)
        pe = float(p_a @ np.array(w) @ p_b)
        r = self._result(
            weights_type="linear", weight_matrix=w,
            parts=_fields(0.7, pe, weighted=True)["parts"],
        )
        assert r.parts.chance == pytest.approx(0.625)
        with pytest.raises(ValueError, match="describe different data"):
            self._result(
                weights_type="linear", weight_matrix=w,
                parts=_fields(0.7, 0.375, weighted=True)["parts"],
            )

    def test_undefined_kappa_has_undefined_ceiling(self):
        """Fewer than two shared subjects: kappa, its parts and kappa_max all NaN."""
        nan = float("nan")
        r = self._result(
            point=nan, kappa_max=nan,
            parts=AgreementParts(observed=nan, chance=nan, kind="agreement", weighted=False),
        )
        assert math.isnan(r.kappa_max)


# ============================================================================ #
#                          CongerKappaResult                                   #
# ============================================================================ #


class TestCongerKappaResult:
    """Conger's kappa: inherits IndividualMarginalResult, always unweighted."""

    def test_valid_construction(self):
        bp = _bp()
        r = CongerKappaResult(point_estimate=0.6, confidence_interval=_ci_around(0.6), balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_conger(0.6))
        assert r.point_estimate == 0.6

    def test_is_individual_marginal_result(self):
        """Conger inherits from IndividualMarginalResult."""
        bp = _bp()
        r = CongerKappaResult(point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_conger(0.6))
        assert isinstance(r, IndividualMarginalResult)

    def test_balance_profile_none_rejected(self):
        with pytest.raises(ValueError, match="balance_profile must not be None"):
            CongerKappaResult(point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=None, weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_conger(0.6))

    def test_parametric_null_not_allowed(self):
        bp = _bp()
        with pytest.raises(ValueError, match="ci_method must be"):
            CongerKappaResult(point_estimate=0.6, confidence_interval=_ci_around(0.6, "parametric_null"), balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None, ci_method="parametric_null", **_conger(0.6))

    def test_ci_method_not_str(self):
        with pytest.raises(TypeError, match="ci_method must be str"):
            CongerKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, 42), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method=42,
                **_conger(0.6),
            )

    def test_ci_method_invalid(self):
        with pytest.raises(ValueError, match="ci_method must be"):
            CongerKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, "invalid"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="invalid",
                **_conger(0.6),
            )

    def test_str_shows_n_raters(self):
        bp = _bp()
        s = str(CongerKappaResult(point_estimate=0.612, confidence_interval=_ci_around(0.612), balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None, ci_method="percentile", **_conger(0.612)))
        assert "Conger's κ" in s
        assert "3 raters, every rater rated every subject" in s

    def test_summary_keys(self):
        bp = _bp()
        d = CongerKappaResult(point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_conger(0.6)).summary()
        assert d["ci_method"] == "bca"
        # No weighted form, so always recorded as unweighted; no is_exact
        assert d["weights_type"] == "identity"
        assert d["weight_matrix"] is None
        assert "is_exact" not in d

    def test_error_prefix(self):
        with pytest.raises(ValueError, match=r"\[CongerKappaResult\] Error"):
            CongerKappaResult(point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=None, weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_conger(0.6))


class TestCongerKappaResultParts:
    """Pe from the raters' marginals; kappa_max for a pair only."""

    def test_incomplete_data_refused(self):
        """One rater missed a subject: fill rate 11/12, not 1."""
        incomplete = _raters(3, n_per_rater=[4, 4, 3])
        with pytest.raises(ValueError, match="Conger's kappa is for complete data"):
            CongerKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca",
                **dict(_conger(0.6), rater_profile=incomplete),
            )

    def test_valid_panel(self):
        r = CongerKappaResult(point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_conger(0.6))
        assert isinstance(r.kappa_max, NotComputed)

    def test_panel_kappa_max_refused(self):
        with pytest.raises(TypeError, match="kappa_max must be NotComputed with 3 raters"):
            CongerKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca",
                **dict(_conger(0.6), kappa_max=1.0),
            )

    def test_pair_gets_cohens_ceiling(self):
        """Two raters: Conger's Pe is Cohen's, and so is the ceiling."""
        r = CongerKappaResult(point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_cohen(0.7))
        assert r.kappa_max == 1.0

    def test_pair_without_kappa_max_refused(self):
        with pytest.raises(TypeError, match="kappa_max must be computed with 2 raters"):
            CongerKappaResult(
                point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca",
                **dict(_cohen(0.7), kappa_max=NotComputed(reason="no reason")),
            )

    def test_fleiss_pe_refused(self):
        """Pooled Pe without Conger's variance term is Fleiss', not Conger's."""
        m = _marginals(_PANEL)
        pooled = float((m.mean(axis=0) ** 2).sum())
        with pytest.raises(ValueError, match="Conger's chance term"):
            CongerKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca",
                **dict(_conger(0.6), parts=_fields(0.6, pooled)["parts"]),
            )

    def test_weighted_parts_refused(self):
        with pytest.raises(ValueError, match="weighted Conger's kappa is not implemented"):
            CongerKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca",
                **dict(_conger(0.6), parts=_fields(0.6, 0.3, weighted=True)["parts"]),
            )


# ============================================================================ #
#                           LightKappaResult                                   #
# ============================================================================ #


class TestLightKappaResult:
    """Light's kappa: adds n_pairs, no parametric_null."""

    def test_valid_construction(self):
        bp = _bp()
        expected_pairs = 3 * (3 - 1) // 2  # three raters
        r = LightKappaResult(
            point_estimate=0.55, confidence_interval=_ci_around(0.55), balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None,
            n_pairs=expected_pairs, ci_method="percentile",
            **_light(0.55),
        )
        assert r.point_estimate == 0.55
        assert r.n_pairs == expected_pairs

    def test_balance_profile_required(self):
        with pytest.raises(ValueError, match="balance_profile must not be None"):
            LightKappaResult(
                point_estimate=0.55, confidence_interval=_ci_around(0.55, "bca"), balance_profile=None, weights_type="identity", random_state=42, weight_matrix=None, n_pairs=3, ci_method="bca",
                **_light(0.55),
            )

    def test_n_pairs_must_match(self):
        """n_pairs must equal C(n_raters, 2)."""
        bp = _bp()
        with pytest.raises(ValueError, match="n_pairs must be"):
            LightKappaResult(
                point_estimate=0.55, confidence_interval=_ci_around(0.55, "bca"), balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None, n_pairs=999, ci_method="bca",
                **_light(0.55),
            )

    def test_parent_checked_before_n_pairs(self):
        """Parents first: a bad seed is reported before a bad n_pairs."""
        with pytest.raises(TypeError, match="random_state must be int or None"):
            LightKappaResult(
                point_estimate=0.55, confidence_interval=_ci_around(0.55, "bca"), balance_profile=_bp(), weights_type="identity", random_state="42", weight_matrix=None,
                n_pairs=3.0, ci_method="bca",
                **_light(0.55),
            )

    def test_n_pairs_bool_refused(self):
        """bool is a subclass of int (PEP 285): True would otherwise pass as 1."""
        with pytest.raises(TypeError, match="n_pairs must be int"):
            LightKappaResult(
                point_estimate=0.55, confidence_interval=_ci_around(0.55, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None,
                n_pairs=True, ci_method="bca",
                **_light(0.55),
            )

    def test_n_pairs_not_int(self):
        with pytest.raises(TypeError, match="n_pairs must be int"):
            LightKappaResult(
                point_estimate=0.55, confidence_interval=_ci_around(0.55, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None,
                n_pairs=3.0, ci_method="bca",
                **_light(0.55),
            )

    def test_ci_method_not_str(self):
        with pytest.raises(TypeError, match="ci_method must be str"):
            LightKappaResult(
                point_estimate=0.55, confidence_interval=_ci_around(0.55, 42), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None,
                n_pairs=3, ci_method=42,
                **_light(0.55),
            )

    def test_parametric_null_not_allowed(self):
        bp = _bp()
        n = 3 * (3 - 1) // 2  # three raters
        with pytest.raises(ValueError, match="ci_method must be"):
            LightKappaResult(
                point_estimate=0.55, confidence_interval=_ci_around(0.55, "parametric_null"), balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None,
                n_pairs=n, ci_method="parametric_null",
                **_light(0.55),
            )

    def test_str_shows_n_pairs(self):
        bp = _bp()
        n = 3 * (3 - 1) // 2  # three raters
        s = str(LightKappaResult(
            point_estimate=0.587, confidence_interval=_ci_around(0.587), balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None, n_pairs=n, ci_method="percentile",
            **_light(0.587),
        ))
        assert "Light's κ" in s
        assert "mean of 3 pair kappas" in s
        assert "3 raters, every rater rated every subject" in s

    def test_summary_keys(self):
        bp = _bp()
        n = 3 * (3 - 1) // 2  # three raters
        d = LightKappaResult(
            point_estimate=0.55, confidence_interval=_ci_around(0.55, "bca"), balance_profile=bp, weights_type="identity", random_state=42, weight_matrix=None, n_pairs=n, ci_method="bca",
            **_light(0.55),
        ).summary()
        assert d["n_pairs"] == n
        assert d["ci_method"] == "bca"

    def test_error_prefix(self):
        with pytest.raises(ValueError, match=r"\[LightKappaResult\] Error"):
            LightKappaResult(
                point_estimate=0.55, confidence_interval=_ci_around(0.55, "bca"), balance_profile=None, weights_type="identity", random_state=42, weight_matrix=None, n_pairs=3, ci_method="bca",
                **_light(0.55),
            )


class TestLightKappaResultPairs:
    """Each pair's parts and ceiling, and the mean of the pair kappas is the point."""

    def test_incomplete_data_refused(self):
        """One rater missed a subject: fill rate 11/12, not 1."""
        incomplete = _raters(3, n_per_rater=[4, 4, 3])
        with pytest.raises(ValueError, match="Light's kappa is for complete data"):
            LightKappaResult(
                point_estimate=0.55, confidence_interval=_ci_around(0.55, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, n_pairs=3, ci_method="bca",
                **dict(_light(0.55), rater_profile=incomplete),
            )

    PAIRS = list(itertools.combinations(range(3), 2))

    def _result(self, point=0.55, **fields):
        kwargs = dict(_light(point), **fields)
        return LightKappaResult(
            point_estimate=point, confidence_interval=_ci_around(point, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, n_pairs=3, ci_method="bca", **kwargs,
        )

    def _pairs_at(self, *kappas):
        return {p: _fields(k, 0.5)["parts"] for p, k in zip(self.PAIRS, kappas)}

    def test_valid(self):
        r = self._result()
        assert list(r.pair_parts) == self.PAIRS

    def test_mean_of_pairs_is_the_point(self):
        r = self._result(point=0.5, pair_parts=self._pairs_at(0.3, 0.5, 0.7))
        assert r.point_estimate == 0.5

    def test_mean_that_is_not_the_point_refused(self):
        with pytest.raises(ValueError, match="mean of the pair kappas is 0.500000, but the point estimate is 0.550000"):
            self._result(pair_parts=self._pairs_at(0.3, 0.5, 0.7))

    def test_undefined_pair_left_out_of_the_mean(self):
        """As light_kappa does: the mean is over the pairs that have a kappa."""
        nan = float("nan")
        pairs = self._pairs_at(0.5, 0.6, 0.0)
        pairs[self.PAIRS[2]] = AgreementParts(observed=nan, chance=nan, kind="agreement", weighted=False)
        r = self._result(point=0.55, pair_parts=pairs)
        assert r.point_estimate == 0.55

    def test_every_pair_undefined_means_nan(self):
        nan = float("nan")
        pairs = {p: AgreementParts(observed=nan, chance=nan, kind="agreement", weighted=False) for p in self.PAIRS}
        r = self._result(point=nan, pair_parts=pairs, pair_kappa_max={p: nan for p in self.PAIRS})
        assert math.isnan(r.point_estimate)

    def test_missing_pair_refused(self):
        pairs = dict(list(_light(0.55)["pair_parts"].items())[:2])
        with pytest.raises(ValueError, match="pair_parts must have one entry for each pair"):
            self._result(pair_parts=pairs)

    def test_pairs_out_of_order_refused(self):
        pairs = dict(reversed(list(_light(0.55)["pair_parts"].items())))
        with pytest.raises(ValueError, match="in order"):
            self._result(pair_parts=pairs)

    def test_weighted_pair_parts_refused(self):
        pairs = {p: _fields(0.55, 0.5, weighted=True)["parts"] for p in self.PAIRS}
        with pytest.raises(TypeError, match="must be unweighted agreement parts"):
            self._result(pair_parts=pairs)

    def test_pair_above_its_ceiling_refused(self):
        ceilings = {p: 0.5 for p in self.PAIRS}
        with pytest.raises(ValueError, match="above its ceiling 0.500000"):
            self._result(pair_kappa_max=ceilings)

    @pytest.mark.parametrize("name", ["parts", "kappa_max"])
    def test_single_parts_or_ceiling_refused(self, name):
        value = _fields(0.55, 0.5)["parts"] if name == "parts" else 1.0
        with pytest.raises(TypeError, match=f"{name} must be NotComputed for Light's kappa"):
            self._result(**{name: value})

    def test_pairs_keyed_by_name_refused(self):
        """A pair is keyed by its positions; the names are in rater_profile."""
        by_name = {
            (_PANEL_RATER_NAMES[i], _PANEL_RATER_NAMES[j]): parts
            for (i, j), parts in _light(0.55)["pair_parts"].items()
        }
        with pytest.raises(ValueError, match="pair of rater positions"):
            self._result(pair_parts=by_name)

    def test_summary_lists_the_pairs(self):
        """Each pair as a permutation result gives it: names and positions."""
        d = self._result().summary()
        assert [e["positions"] for e in d["pairs"]] == [list(p) for p in self.PAIRS]
        assert [e["raters"] for e in d["pairs"]] == [
            [_PANEL_RATER_NAMES[i], _PANEL_RATER_NAMES[j]] for i, j in self.PAIRS
        ]
        assert d["pairs"][0]["kappa_max"] == 1.0
        assert d["parts"]["not_computed"] == "a mean of pairs"


class TestPrintedForm:
    """Three lines: the number, what it is made of, the data it was computed on."""

    def test_fleiss_three_lines(self):
        ci = _ci(0.5, 0.7)
        r = FleissKappaResult(
            point_estimate=0.6, confidence_interval=ci, balance_profile=_bp(), ci_method="percentile",
            weights_type="identity", random_state=42, weight_matrix=None, **_pooled(0.6),
        )
        lines = str(r).splitlines()
        assert lines[0] == "Fleiss' κ = 0.600 [0.500, 0.700] (95% CI, method: percentile, n=1000)"
        assert lines[1] == f"  {r.parts}; κ_max not computed (pooled shares)"
        assert lines[2] == "  4 subjects; 3 raters; unweighted; exact formula; seed 42"

    def test_cohen_ceiling_and_both_raters(self):
        r = CohenKappaResult(
            point_estimate=0.7, confidence_interval=_ci_around(0.7, "bca"), balance_profile=_bp(), ci_method="bca",
            weights_type="identity", random_state=42, weight_matrix=None, **_cohen(0.7),
        )
        assert "κ_max = 1.000 (these raters' marginals)" in str(r)
        assert "4 subjects; unweighted" in str(r)

    def test_every_subject_is_used(self):
        """A subject the coefficient left out is an error, not a printed count."""
        fewer = AgreementProfile.build_from_ratings(ratings_from_counts(BALANCED_NIJ[:3]))
        with pytest.raises(
            ValueError, match="the data has 4 subjects, but the agreement profile uses 3",
        ):
            FleissKappaResult(
                point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None,
                **dict(_pooled(0.6), agreement_profile=fewer),
            )

    def test_conger_panel_has_no_ceiling(self):
        r = CongerKappaResult(point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, ci_method="bca", **_conger(0.6))
        assert "κ_max not computed (3 or more raters)" in str(r)

    def test_light_spread_and_undefined_pairs(self):
        nan = float("nan")
        pairs = list(itertools.combinations(range(3), 2))
        parts = {
            pairs[0]: _fields(0.4, 0.5)["parts"],
            pairs[1]: _fields(0.6, 0.5)["parts"],
            pairs[2]: AgreementParts(observed=nan, chance=nan, kind="agreement", weighted=False),
        }
        r = LightKappaResult(
            point_estimate=0.5, confidence_interval=_ci_around(0.5, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, n_pairs=3, ci_method="bca",
            **dict(_light(0.5), pair_parts=parts),
        )
        assert "mean of 2 of 3 pair kappas (the rest undefined), 0.40 to 0.60" in str(r)

    def test_light_equal_pairs_print_one_value(self):
        r = LightKappaResult(
            point_estimate=0.5, confidence_interval=_ci_around(0.5, "bca"), balance_profile=_bp(), weights_type="identity", random_state=42, weight_matrix=None, n_pairs=3, ci_method="bca", **_light(0.5),
        )
        assert "mean of 3 pair kappas, all 0.50" in str(r)

    def test_profile_not_printed_with_the_result(self):
        """The tables print on their own: print(result.agreement_profile)."""
        r = FleissKappaResult(
            point_estimate=0.6, confidence_interval=_ci_around(0.6, "bca"), balance_profile=_bp(), ci_method="bca", weights_type="identity", random_state=42, weight_matrix=None, **_pooled(0.6),
        )
        assert len(str(r).splitlines()) == 3
        assert "How often" not in str(r)


class TestPermutationRaterNames:
    """
    A permutation result keeps the panel's RaterProfile, whose names are in
    position order. Pairs and subsets stay keyed by position; the table, the
    frame, the summary and the plots name the raters.
    """

    def test_rater_profile_required(self):
        """Names alone are not enough: the container holds a RaterProfile,
        which checks its own names and counts (see test_data_profiles)."""
        with pytest.raises(TypeError, match="rater_profile must be RaterProfile, got tuple"):
            PairwisePermutationResult(**_pairwise_kwargs(rater_profile=("ann", "bob", "cat")))

    def test_both_profiles_describe_the_same_subjects(self):
        with pytest.raises(ValueError, match="rater_profile has 5 subjects but balance_profile has 4"):
            PairwisePermutationResult(**_pairwise_kwargs(
                rater_profile=_raters(names=RATER_NAMES, n_subjects=5),
            ))

    def test_rater_names_read_the_profile(self):
        """A shortcut, not a second copy."""
        r = PairwisePermutationResult(**_pairwise_kwargs())
        assert r.rater_names is r.rater_profile.rater_names == RATER_NAMES

    def test_key_position_must_exist(self):
        units = _units(PAIRS)
        units[(1, 3)] = units.pop((1, 2))
        with pytest.raises(ValueError, match=r"pair \(1, 3\) names a rater position beyond the 3"):
            PairwisePermutationResult(**_pairwise_kwargs(pair_results=units))

    def test_keys_stay_positions(self):
        r = PairwisePermutationResult(**_pairwise_kwargs())
        assert set(r.pair_results) == set(PAIRS)

    def test_every_k_shares_the_profile(self):
        kw = _multi_k_kwargs()
        kw["per_k_results"][3] = SubsetPermutationResult(**_subset_k3_kwargs(
            balance_profile=kw["balance_profile"], rater_profile=_raters(names=("ann", "bob", "dan")),
        ))
        with pytest.raises(ValueError, match=r"per_k_results\[3\] has a different rater_profile"):
            MultiKSubsetResult(**kw)

    def test_not_computed_row_named_too(self):
        units = _units(PAIRS)
        units[(1, 2)] = NotComputed(reason="raters bob, cat share 0 subjects")
        r = PairwisePermutationResult(**_pairwise_kwargs(pair_results=units, mean_over_pairs=0.5))
        row = next(line for line in str(r).splitlines() if line.startswith("    bob, cat"))
        assert "not computed" in row


class TestPermutationPrintedForm:
    """Every pair or subset listed up to the limit; to_frame() holds them all."""

    def test_rows_and_frame_agree(self):
        r = PairwisePermutationResult(**_pairwise_kwargs())
        frame = r.to_frame()
        assert list(frame["raters"]) == ["ann, bob", "ann, cat", "bob, cat"]
        assert list(frame["positions"]) == ["0, 1", "0, 2", "1, 2"]
        assert list(frame["point_estimate"]) == [0.6, 0.4, 0.5]
        # Each pair's subjects come from its own result
        assert list(frame["subjects"]) == [4, 4, 4]
        assert frame["not_computed"].isna().all()
        rows = [line for line in str(r).splitlines() if line.startswith("    ")][1:]
        for line, (_, row) in zip(rows, frame.iterrows()):
            assert line.split()[:3] == [*row["raters"].split(), f"{row['point_estimate']:.3f}"]
            assert f"[{row['ci_lower']:.3f}, {row['ci_upper']:.3f}]" in line

    def test_frame_round_trips_through_csv(self, tmp_path):
        import pandas as pd

        frame = SubsetPermutationResult(**_subset_kwargs()).to_frame()
        path = tmp_path / "subsets.csv"
        frame.to_csv(path, index=False)
        back = pd.read_csv(path)
        pd.testing.assert_frame_equal(back, frame, check_dtype=False)

    def test_empty_cells_round_trip_through_csv(self, tmp_path):
        """Empty cells are NaN, not None: CSV cannot tell None from empty,
        so None came back as NaN and the saved table no longer matched."""
        import pandas as pd

        units = _units(SUBSETS_K2, "fleiss_kappa")
        units[(0, 2)] = _unit(
            float("nan"), "fleiss_kappa",
            ci=_undefined_ci(method_intended="percentile"),
        )
        units[(1, 2)] = NotComputed(reason="raters 1, 2 share 0 subjects")
        frame = SubsetPermutationResult(**_subset_kwargs(
            subset_results=units, mean_over_subsets=0.6,
        )).to_frame()
        assert frame["method_used"].isna().tolist() == [False, True, True]
        assert frame["point_outside_interval"].isna().tolist() == [False, False, True]
        assert frame["not_computed"].isna().tolist() == [True, True, False]
        path = tmp_path / "subsets.csv"
        frame.to_csv(path, index=False)
        back = pd.read_csv(path)
        pd.testing.assert_frame_equal(back, frame, check_dtype=False)

    def test_at_the_limit_every_row_is_listed(self, monkeypatch):
        import interrater.contracts as contracts

        monkeypatch.setattr(contracts, "MAX_ROWS_PRINTED", 3)
        s = str(PairwisePermutationResult(**_pairwise_kwargs()))
        assert "too many to list" not in s
        assert all(f"    {RATER_NAMES[a]}, {RATER_NAMES[b]}" in s for a, b in PAIRS)

    def test_above_the_limit_points_to_to_frame(self, monkeypatch):
        import interrater.contracts as contracts

        monkeypatch.setattr(contracts, "MAX_ROWS_PRINTED", 2)
        s = str(PairwisePermutationResult(**_pairwise_kwargs()))
        assert '3 pairs, too many to list here: result.to_frame() has them all, e.g. result.to_frame().to_csv("pairs.csv")' in s
        assert "    ann, bob" not in s

    def test_limit_lives_in_contracts(self):
        from interrater.contracts import MAX_ROWS_PRINTED

        assert MAX_ROWS_PRINTED == 100

    def test_warning_only_for_the_independent_mean(self):
        correlated = str(PairwisePermutationResult(**_pairwise_with_bootstrap()))
        independent = str(PairwisePermutationResult(**_pairwise_with_bootstrap(
            bootstrap_mean_method="independent",
        )))
        assert "!" not in correlated
        lines = independent.splitlines()
        assert lines[0].endswith("independent bootstrap")
        assert lines[1].startswith("  ! independent bootstrap: ignores the correlation")

    def test_fallback_and_failures_noted_on_the_row(self):
        bca = dict(
            method_intended="bca", method_used="bca",
            acceleration=0.0, bias_correction=0.0,
        )
        units = {p: _unit(v, ci=_ci(0.3, 0.6, point=v, **bca)) for p, v in PAIRS.items()}
        units[(0, 2)] = _unit(0.4, ci=_ci(
            0.3, 0.5, method_intended="bca", method_used="percentile",
            n_failed=12, n_resamples=1012,
        ))
        s = str(PairwisePermutationResult(**_pairwise_kwargs(
            ci_method="bca", pair_results=units,
        )))
        row = next(line for line in s.splitlines() if line.startswith("    ann, cat"))
        assert row.endswith("percentile [bca requested]; 12 failed")

    def test_short_intervals_said_once_under_the_list(self):
        units = {
            p: _unit(v, ci=_ci(v - 0.1, v + 0.1, n_resamples=100))
            for p, v in PAIRS.items()
        }
        s = str(PairwisePermutationResult(**_pairwise_kwargs(pair_results=units)))
        assert s.splitlines()[-1] == "  3 of 3 intervals rest on fewer usable draws than the 250 recommended"

    def test_undefined_pair_says_so(self):
        units = _units(PAIRS)
        units[(1, 2)] = _unit(
            float("nan"), ci=_undefined_ci(method_intended="percentile"),
        )
        r = PairwisePermutationResult(**_pairwise_kwargs(
            pair_results=units, mean_over_pairs=0.5,
        ))
        row = next(line for line in str(r).splitlines() if line.startswith("    bob, cat"))
        assert row.split()[2:4] == ["undefined", "[undefined]"]
        assert row.endswith("method: none [percentile requested]; all 200 failed")

    def test_point_outside_interval_on_the_row_and_in_the_frame(self):
        """A pair's own flag, said where the pair is listed: no warning
        is raised, so the table is where it shows."""
        units = _units(PAIRS)
        units[(0, 2)] = _unit(0.4, ci=_ci(0.45, 0.60))
        r = PairwisePermutationResult(**_pairwise_kwargs(pair_results=units))
        row = next(line for line in str(r).splitlines() if line.startswith("    ann, cat"))
        assert row.endswith("POINT OUTSIDE INTERVAL")
        other = next(line for line in str(r).splitlines() if line.startswith("    ann, bob"))
        assert "POINT OUTSIDE INTERVAL" not in other
        assert list(r.to_frame()["point_outside_interval"]) == [False, True, False]

    def test_not_computed_pair_says_why(self):
        """Not computed is not undefined: there was no result to compute."""
        units = _units(PAIRS)
        units[(1, 2)] = NotComputed(reason="raters 1, 2 share 0 subjects")
        r = PairwisePermutationResult(**_pairwise_kwargs(
            pair_results=units, mean_over_pairs=0.5,
        ))
        row = next(line for line in str(r).splitlines() if line.startswith("    bob, cat"))
        assert row.split()[2:4] == ["not", "computed"]
        assert row.endswith("raters 1, 2 share 0 subjects")
        frame = r.to_frame()
        last = frame.iloc[2]
        assert np.isnan(last["point_estimate"]) and np.isnan(last["ci_lower"])
        assert last["not_computed"] == "raters 1, 2 share 0 subjects"


# ============================================================================
# Numbers from numpy
# ============================================================================

class TestNumpyNumbers:
    """
    A number from numpy is accepted wherever a Python number is, and
    summary() gives it back as a plain float.

    Every float field takes int, float, np.integer or np.floating (not
    bool). np.float32 is not a subclass of float and np.int64 not of int,
    so a check on (int, float) alone refused them.
    """

    def test_point_from_numpy(self):
        r = _pe(np.float32(0.5), _ci(0.3, 0.7))
        assert type(r.summary()["point_estimate"]) is float

    def test_point_numpy_float64_summarized_as_float(self):
        # np.float64 passes isinstance(float), but is not a plain float
        r = _pe(np.float64(0.5), _ci(0.3, 0.7))
        assert type(r.summary()["point_estimate"]) is float

    def test_kappa_max_from_numpy(self):
        kwargs = dict(_NOT_UNDER_TEST, kappa_max=np.float32(0.9))
        r = PointEstimateResult(
            point_estimate=0.5, confidence_interval=_ci(0.3, 0.7), balance_profile=_bp(),
            weights_type="identity", random_state=42, weight_matrix=None,
            ci_method="percentile", **kwargs,
        )
        assert r.summary()["kappa_max"] == pytest.approx(0.9)

    def test_agreement_parts_from_numpy(self):
        parts = AgreementParts(
            observed=np.float32(0.75), chance=np.float32(0.5),
            kind="agreement", weighted=False,
        )
        assert parts.compute_coefficient() == pytest.approx(0.5)

    def test_light_pair_ceiling_from_numpy(self):
        fields = _light(0.55)
        fields["pair_kappa_max"] = {p: np.float32(1.0) for p in fields["pair_kappa_max"]}
        r = LightKappaResult(
            point_estimate=0.55, confidence_interval=_ci_around(0.55), balance_profile=_bp(),
            weights_type="identity", random_state=42, weight_matrix=None,
            n_pairs=3, ci_method="percentile", **fields,
        )
        assert r.point_estimate == 0.55

    def test_interval_bounds_from_numpy_ints(self):
        ci = _parametric_ci(np.int64(0), np.int64(1))
        assert (type(ci.lower), type(ci.upper)) == (float, float)

    def test_pairwise_mean_summarized_as_float(self):
        r = PairwisePermutationResult(**_pairwise_kwargs(mean_over_pairs=np.float64(PAIRWISE_MEAN)))
        assert type(r.summary()["mean_over_pairs"]) is float

    def test_subset_mean_summarized_as_float(self):
        kwargs = _subset_kwargs()
        kwargs["mean_over_subsets"] = np.float64(kwargs["mean_over_subsets"])
        r = SubsetPermutationResult(**kwargs)
        assert type(r.summary()["mean_over_subsets"]) is float

    def test_hypothesis_test_refuses_numpy_nan_point(self):
        # The NaN check ran only on (int, float), so a float32 NaN got past it
        with pytest.raises(ValueError, match="undefined"):
            _permutation_test(point_estimate=np.float32("nan"))

    def test_bool_still_refused(self):
        with pytest.raises(TypeError, match="point_estimate must be float"):
            _pe(True, _ci(0.3, 0.7))


# ============================================================================
# BootstrapCIResult.notes(): what a table row says beside the bounds
# ============================================================================

class TestBootstrapNotes:
    """
    notes() names a fallback, a method that never ran, and failed draws, and
    nothing else; the interval's own printed form uses the same phrases.
    """

    def test_clean_interval_has_no_notes(self):
        assert _ci(0.3, 0.7).notes() == []

    def test_fallback_named(self):
        ci = _ci(0.3, 0.7, method_intended="bca", method_used="percentile")
        assert ci.notes() == ["method: percentile [bca requested]"]

    def test_failed_draws_counted(self):
        ci = _ci(0.3, 0.7, n_resamples=1200, n_failed=12)
        assert ci.notes() == ["12 failed"]

    def test_nothing_ran(self):
        ci = _ci(float("nan"), float("nan"), method_intended="bca",
                 method_used=None, n_resamples=200, n_failed=200)
        assert ci.notes() == ["method: none [bca requested]", "all 200 failed"]

    def test_printed_form_uses_the_same_phrases(self):
        ci = _ci(0.3, 0.7, method_intended="bca", method_used="percentile",
                 n_resamples=1200, n_failed=12)
        for note in ci.notes():
            assert note in str(ci)
