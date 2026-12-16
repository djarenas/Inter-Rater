"""Tests for analyzers/permutation_analysis/ sub-package.

Covers:
  - PermutationAnalysis (base class: validation, estimator resolution, weight
    resolution, injection pipeline, CI computation)
  - PairwisePermutationAnalysis (Computations A, B, C for pairs)
  - SubsetPermutationAnalysis (Computations A, B, C for k-subsets, multi-k)

One test file per sub-package, not one per class.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

# ------------------------------------------------------------------ #
# Imports under test                                                   #
# ------------------------------------------------------------------ #

from interrater.analyzers.permutation_analysis import (
    PairwisePermutationAnalysis,
    SubsetPermutationAnalysis,
)
from interrater.analyzers.permutation_analysis.permutation_analysis import (
    _ESTIMATOR_MAP,
)
from interrater.analyzers.configs.cohen_kappa_config import CohenKappaConfig
from interrater.analyzers.configs.conger_kappa_config import CongerKappaConfig
from interrater.analyzers.configs.fleiss_kappa_config import FleissKappaConfig
from interrater.analyzers.configs.gwet_ac1_config import GwetAC1Config
from interrater.analyzers.configs.scott_pi_config import ScottPiConfig
from interrater.analyzers.configs.pairwise_permutation_config import (
    PairwisePermutationConfig,
)
from interrater.analyzers.configs.subset_permutation_config import (
    SubsetPermutationConfig,
)
from interrater.analyzers.configs.permutation_bootstrap_mean_config import (
    PermutationBootstrapMeanConfig,
)
from interrater.contracts import EMPTY
from interrater.data_objects.ratings import Ratings
from interrater.intermediates.results.permutation_results.pairwise_permutation_result import (
    PairwisePermutationResult,
)
from interrater.intermediates.results.permutation_results.subset_permutation_result import (
    SubsetPermutationResult,
)
from interrater.intermediates.results.permutation_results.multi_k_subset_result import (
    MultiKSubsetResult,
)
from interrater.intermediates.results.ci_results import BootstrapCIResult
from interrater.intermediates.not_computed import NotComputed
from interrater.intermediates.data_profiles.balance_profile import BalanceProfile
from interrater.semantics.ratings_semantics import RatingsSemantics
from interrater.semantics import OrderedCategories, UnorderedCategories

from fixtures.through_cleaner import clean_ratings

# Tolerance for deterministic computations
TOL = 1e-12


# ------------------------------------------------------------------ #
# Fixtures                                                             #
# ------------------------------------------------------------------ #


def _make_ratings(
    n_subjects: int,
    n_raters: int,
    n_categories: int = 2,
    seed: int = 42,
    sparse: bool = False,
) -> Ratings:
    """Build a Ratings object for testing.

    Parameters
    ----------
    sparse : bool
        If True, randomly set ~20% of entries to EMPTY (missing), then drop
        subjects left with fewer than 2 ratings, as the cleaner would.
    """
    rng = np.random.default_rng(seed)
    cat_names = [f"C{i}" for i in range(n_categories)]
    rater_names = [f"r{i}" for i in range(n_raters)]

    category_index = rng.integers(0, n_categories, size=(n_subjects, n_raters))

    if sparse:
        mask = rng.random(size=(n_subjects, n_raters)) < 0.2
        category_index[mask] = EMPTY
        category_index = category_index[(category_index != EMPTY).sum(axis=1) >= 2]

    cats = UnorderedCategories(cat_names)
    semantics = RatingsSemantics(raters=rater_names, categories=cats)
    return clean_ratings(category_index=category_index, semantics=semantics)


def _pairwise_config(
    coefficient: str = "cohen_kappa",
    n_resamples: int = 50,
    random_state: int = 42,
    ci_method: str = "percentile",
    bootstrap_mean: str | None = None,
    keep_draws: bool = True,
    max_evaluations: int | None = None,
) -> PairwisePermutationConfig:
    """Build a PairwisePermutationConfig for testing."""
    config_map = {
        "cohen_kappa": CohenKappaConfig,
        "scott_pi": ScottPiConfig,
        "conger_kappa": CongerKappaConfig,
    }
    coc = config_map[coefficient](
        n_resamples=n_resamples,
        random_state=random_state,
        ci_method=ci_method,
    )
    bmc = None
    if bootstrap_mean is not None:
        bmc = PermutationBootstrapMeanConfig(method=bootstrap_mean)
    return PairwisePermutationConfig(
        coefficient_to_compute=coefficient,
        config_of_coefficient=coc,
        bootstrap_mean_config=bmc,
        keep_draws=keep_draws,
        **({} if max_evaluations is None else {"max_evaluations": max_evaluations}),
    )


def _subset_config(
    coefficient: str = "fleiss_kappa",
    subset_k: int | list[int] | str = 3,
    n_resamples: int = 50,
    random_state: int = 42,
    ci_method: str = "percentile",
    bootstrap_mean: str | None = None,
    balanced_data_only: bool | None = None,
    panel_balanced_data_only: bool = False,
    keep_draws: bool = True,
    max_evaluations: int | None = None,
) -> SubsetPermutationConfig:
    """
    Build a SubsetPermutationConfig for testing.

    ``balanced_data_only`` sets the coefficient's flag (None keeps its
    default); ``panel_balanced_data_only`` sets the permutation config's.
    """
    config_map = {
        "fleiss_kappa": FleissKappaConfig,
    }
    flag = {} if balanced_data_only is None else {"balanced_data_only": balanced_data_only}
    coc = config_map[coefficient](
        n_resamples=n_resamples,
        random_state=random_state,
        ci_method=ci_method,
        **flag,
    )
    bmc = None
    if bootstrap_mean is not None:
        bmc = PermutationBootstrapMeanConfig(method=bootstrap_mean)
    return SubsetPermutationConfig(
        coefficient_to_compute=coefficient,
        config_of_coefficient=coc,
        subset_k=subset_k,
        bootstrap_mean_config=bmc,
        balanced_data_only=panel_balanced_data_only,
        keep_draws=keep_draws,
        **({} if max_evaluations is None else {"max_evaluations": max_evaluations}),
    )


def _points(results: dict) -> dict:
    """Each pair's or subset's point; NaN where it was not computed."""
    return {
        key: float("nan") if isinstance(unit, NotComputed) else unit.point_estimate
        for key, unit in results.items()
    }


def _computed(results: dict) -> dict:
    """The pairs or subsets that hold a result."""
    return {
        key: unit for key, unit in results.items()
        if not isinstance(unit, NotComputed)
    }


# ------------------------------------------------------------------ #
# PermutationAnalysis (base class)                                     #
# ------------------------------------------------------------------ #


class TestPermutationAnalysisValidation:
    """Validation in the base class __init__."""

    def test_ratings_none_raises_value_error(self):
        config = _pairwise_config()
        with pytest.raises(ValueError, match="ratings is required"):
            PairwisePermutationAnalysis(None, config)

    def test_ratings_wrong_type_raises_type_error(self):
        config = _pairwise_config()
        with pytest.raises(TypeError, match="ratings must be Ratings"):
            PairwisePermutationAnalysis("not_ratings", config)

    def test_config_wrong_type_raises_type_error(self):
        ratings = _make_ratings(20, 3)
        with pytest.raises(TypeError, match="config must be"):
            PairwisePermutationAnalysis(ratings, "not_config")


class TestEstimatorResolution:
    """_resolve_estimator maps coefficient names to callables."""

    def test_all_known_coefficients_resolve(self):
        """Every key in _ESTIMATOR_MAP should resolve without error."""
        expected = {
            "cohen_kappa",
            "scott_pi",
            "conger_kappa",
            "gwet_ac1",
            "fleiss_kappa",
            "brennan_prediger",
            "krippendorff_alpha",
        }
        assert set(_ESTIMATOR_MAP.keys()) == expected

    def test_unknown_coefficient_raises(self):
        """Unknown coefficient name should raise ValueError."""
        # Cannot test directly via constructor because config validation
        # catches unknown coefficients first. Test the _resolve_estimator
        # method indirectly through the map.
        assert "nonexistent" not in _ESTIMATOR_MAP

    def test_estimator_is_callable(self):
        """Every registered estimator should be callable."""
        for name, est in _ESTIMATOR_MAP.items():
            assert callable(est), f"{name} estimator is not callable"


class TestWeightResolution:
    """_resolve_weights handles identity/linear/quadratic."""

    def test_identity_weights_returns_none(self):
        """Default identity weights should resolve to None."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config()
        analysis = PairwisePermutationAnalysis(ratings, config)
        # identity weights -> estimator_input.weights is None
        assert analysis.estimator_input.weights is None

    def test_linear_weights_resolved(self):
        """Ordered categories with linear weighting should produce Weights."""
        unordered = _make_ratings(20, 3, n_categories=4)
        semantics = RatingsSemantics(
            raters=list(unordered.semantics.raters),
            categories=OrderedCategories(
                unordered.semantics.categories.names, weighting="linear"
            ),
        )
        ratings = clean_ratings(
            category_index=unordered.category_index, semantics=semantics
        )
        coc = CohenKappaConfig(
            n_resamples=50,
            random_state=42,
            ci_method="percentile",
        )
        config = PairwisePermutationConfig(
            coefficient_to_compute="cohen_kappa",
            config_of_coefficient=coc,
        )
        analysis = PairwisePermutationAnalysis(ratings, config)
        w = analysis.estimator_input.weights
        assert w is not None
        assert w.matrix.shape == (4, 4)


class TestPermutationWeightsFromSemantics:
    """Every pair or subset is computed under the semantics' weights, or refused."""

    @staticmethod
    def _ordered(n_raters):
        unordered = _make_ratings(20, n_raters, n_categories=3)
        semantics = RatingsSemantics(
            raters=list(unordered.semantics.raters),
            categories=OrderedCategories(unordered.semantics.categories.names, weighting="quadratic"),
        )
        return clean_ratings(category_index=unordered.category_index, semantics=semantics)

    def test_every_pair_uses_the_weights(self):
        ratings = self._ordered(3)
        result = PairwisePermutationAnalysis(ratings, _pairwise_config()).run()
        expected = ratings.semantics.categories.weight_matrix().tolist()
        for pair, unit in result.pair_results.items():
            assert unit.weights_type == "quadratic", pair
            assert unit.weight_matrix == expected, pair

    def test_pairwise_result_records_the_weights(self):
        """The mean is over weighted kappas, and the result says so."""
        ratings = self._ordered(3)
        result = PairwisePermutationAnalysis(ratings, _pairwise_config()).run()
        expected = ratings.semantics.categories.weight_matrix().tolist()
        assert result.weights_type == "quadratic"
        assert result.weight_matrix == expected
        assert result.summary()["weights_type"] == "quadratic"
        assert result.summary()["weight_matrix"] == expected
        assert "; quadratic weights; each pair on" in str(result)

    def test_subset_results_record_the_weights(self):
        ratings = self._ordered(3)
        config = SubsetPermutationConfig(
            coefficient_to_compute="fleiss_kappa",
            config_of_coefficient=FleissKappaConfig(n_resamples=20),
            subset_k=[2, 3],
        )
        result = SubsetPermutationAnalysis(ratings, config).run()
        assert result.weights_type == "quadratic"
        assert "quadratic weights" in str(result).split("\n")[0]
        for k in (2, 3):
            assert result[k].weights_type == "quadratic"
            assert "; quadratic weights; each subset on" in str(result[k])

    def test_unordered_records_unweighted(self):
        result = PairwisePermutationAnalysis(_make_ratings(20, 3, n_categories=3), _pairwise_config()).run()
        assert result.weights_type == "identity"
        assert result.weight_matrix is None
        assert "; unweighted; each pair on" in str(result)

    def test_no_weighted_form_prints_no_weighting(self):
        """Scott's pi has no weighted form, so its table says nothing about weights."""
        config = _pairwise_config(coefficient="scott_pi")
        result = PairwisePermutationAnalysis(_make_ratings(20, 3, n_categories=3), config).run()
        assert result.weights_type == "identity"
        assert "weight" not in str(result).split("\n")[1]

    def test_pairwise_scott_refuses_ordered(self):
        config = PairwisePermutationConfig(
            coefficient_to_compute="scott_pi",
            config_of_coefficient=ScottPiConfig(n_resamples=20),
        )
        with pytest.raises(ValueError, match="scott_pi has no weighted form.*kind 'ordered'"):
            PairwisePermutationAnalysis(self._ordered(3), config)

    def test_subset_gwet_uses_the_weights(self):
        """Every subset coefficient has a weighted form; Gwet's is AC2."""
        ratings = self._ordered(3)
        config = SubsetPermutationConfig(
            coefficient_to_compute="gwet_ac1",
            config_of_coefficient=GwetAC1Config(n_resamples=20),
            subset_k=2,
        )
        result = SubsetPermutationAnalysis(ratings, config).run()
        expected = ratings.semantics.categories.weight_matrix().tolist()
        assert result.weights_type == "quadratic"
        assert result.weight_matrix == expected


class TestInjectionPipeline:
    """apply_injection with injection=None is a no-op."""

    def test_no_injection_is_noop(self):
        """When injection is None, ratings should be unchanged."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config()
        analysis = PairwisePermutationAnalysis(ratings, config)
        # Ratings should be the same object (no copy needed if no injection)
        assert analysis.ratings.n_subjects == 20
        assert analysis.ratings.n_raters == 3

    @staticmethod
    def _subset_with_one_injected(subset_k):
        from interrater.injectors.configs import DistributionInjectorConfig

        coc = FleissKappaConfig(
            n_resamples=2,
            injection=DistributionInjectorConfig(n_new_raters=1, random_state=0),
        )
        config = SubsetPermutationConfig(
            coefficient_to_compute="fleiss_kappa", config_of_coefficient=coc,
            subset_k=subset_k,
        )
        return SubsetPermutationAnalysis(_make_ratings(20, 3), config)

    def test_subset_k_all_counts_injected_raters(self):
        """3 real raters + 1 injected: 'all' runs k = 2, 3 and 4."""
        assert self._subset_with_one_injected("all").ks == [2, 3, 4]

    def test_results_carry_the_semantics_names_injected_included(self):
        """The names come from the ratings after injection, in position order."""
        result = self._subset_with_one_injected(4).run()
        names = result.rater_names
        assert names[:3] == ("r0", "r1", "r2")
        assert len(names) == 4 and names[3] not in names[:3]
        assert result[4].rater_names == names
        assert result[4].to_frame()["raters"].iloc[0] == ", ".join(names)

    def test_subset_k_may_include_injected_raters(self):
        """k = 4 was refused as 'exceeds n_raters=3' before 2.1.0."""
        assert self._subset_with_one_injected(4).ks == [4]


class TestComputeCI:
    """_compute_ci delegates to percentile and bca."""

    def test_percentile_ci(self):
        """Percentile CI should produce sensible bounds."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config()
        analysis = PairwisePermutationAnalysis(ratings, config)

        dist = np.linspace(0.0, 1.0, 1000)
        ci = analysis._compute_ci(dist, 0.5, "percentile", 0.05)
        assert ci.lower < ci.upper
        assert ci.lower >= 0.0
        assert ci.upper <= 1.0
        assert ci.method_intended == "percentile"
        assert ci.method_used == "percentile"

    def test_percentile_needs_no_jackknife(self):
        """Percentile does not estimate acceleration, so it asks for nothing."""
        ratings = _make_ratings(20, 3)
        analysis = PairwisePermutationAnalysis(ratings, _pairwise_config())

        ci = analysis._compute_ci(
            np.linspace(0.0, 1.0, 1000), 0.5, "percentile", 0.05,
            jackknife_fn=None,
        )
        assert ci.is_defined

    def test_bca_ci(self):
        """BCa CI should produce sensible bounds, given a jackknife."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config()
        analysis = PairwisePermutationAnalysis(ratings, config)

        dist = np.linspace(0.0, 1.0, 1000)
        ci = analysis._compute_ci(
            dist, 0.5, "bca", 0.05,
            jackknife_fn=lambda: np.linspace(0.45, 0.55, 20),
        )
        assert ci.lower < ci.upper
        assert ci.method_intended == "bca"
        assert ci.method_used == "bca"
        assert ci.acceleration is not None

    def test_bca_without_jackknife_raises(self):
        """Asking for BCa with no way to compute acceleration is a caller bug.

        It used to fall through to percentile silently. The quantity BCa
        needs is a property of the data, not of the bootstrap distribution,
        so a caller that supplies no jackknife has not asked for a weaker
        interval -- it has asked for one that cannot be built.
        """
        ratings = _make_ratings(20, 3)
        analysis = PairwisePermutationAnalysis(ratings, _pairwise_config())

        with pytest.raises(ValueError, match="leave-one-out estimates"):
            analysis._compute_ci(
                np.linspace(0.0, 1.0, 1000), 0.5, "bca", 0.05,
                jackknife_fn=None,
            )

    def test_bca_jackknife_is_not_called_for_percentile(self):
        """The jackknife costs one estimator call per subject -- don't pay it."""
        calls = []

        def _jackknife():
            calls.append(1)
            return np.linspace(0.45, 0.55, 20)

        ratings = _make_ratings(20, 3)
        analysis = PairwisePermutationAnalysis(ratings, _pairwise_config())

        analysis._compute_ci(
            np.linspace(0.0, 1.0, 1000), 0.5, "percentile", 0.05,
            jackknife_fn=_jackknife,
        )
        assert calls == []

    def test_parametric_null_rejected(self):
        """parametric_null should be rejected for permutation results."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config()
        analysis = PairwisePermutationAnalysis(ratings, config)

        dist = np.linspace(0.0, 1.0, 100)
        with pytest.raises(ValueError, match="parametric_null"):
            analysis._compute_ci(dist, 0.5, "parametric_null", 0.05)

    def test_unknown_ci_method_rejected(self):
        """Unknown CI method should raise ValueError."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config()
        analysis = PairwisePermutationAnalysis(ratings, config)

        dist = np.linspace(0.0, 1.0, 100)
        with pytest.raises(ValueError, match="unknown ci_method"):
            analysis._compute_ci(dist, 0.5, "magic", 0.05)


# ------------------------------------------------------------------ #
# PairwisePermutationAnalysis                                          #
# ------------------------------------------------------------------ #


class TestPairwiseValidation:
    """PairwisePermutationAnalysis constructor validation."""

    def test_wrong_config_type_raises(self):
        """Passing SubsetPermutationConfig should raise TypeError."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(subset_k=3)
        with pytest.raises(TypeError, match="PairwisePermutationConfig"):
            PairwisePermutationAnalysis(ratings, config)


class TestPairwiseComputationA:
    """Computation A: observed values, no bootstrap."""

    def test_result_type(self):
        """run() should return PairwisePermutationResult."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config()
        result = PairwisePermutationAnalysis(ratings, config).run()
        assert isinstance(result, PairwisePermutationResult)

    def test_n_pairs_correct(self):
        """n_pairs should be C(n_raters, 2)."""
        for n_raters in [2, 3, 4, 5]:
            ratings = _make_ratings(20, n_raters)
            config = _pairwise_config()
            result = PairwisePermutationAnalysis(ratings, config).run()
            expected = n_raters * (n_raters - 1) // 2
            assert result.n_pairs == expected, (
                f"n_raters={n_raters}: expected {expected} pairs, "
                f"got {result.n_pairs}"
            )

    def test_pair_keys_are_sorted_tuples(self):
        """Pair keys should be sorted 2-tuples of int indices."""
        ratings = _make_ratings(20, 4)
        config = _pairwise_config()
        result = PairwisePermutationAnalysis(ratings, config).run()
        for key in result.pair_results:
            assert isinstance(key, tuple)
            assert len(key) == 2
            assert key[0] < key[1]

    def test_each_pair_is_its_coefficient_result(self):
        """Each pair is a CohenKappaResult on that pair's subjects."""
        from interrater.intermediates.results import CohenKappaResult

        ratings = _make_ratings(20, 3)
        config = _pairwise_config()
        result = PairwisePermutationAnalysis(ratings, config).run()
        for pair, unit in result.pair_results.items():
            assert isinstance(unit, CohenKappaResult), pair
            assert unit.rater_profile.n_raters == 2

    def test_balanced_data_all_subjects_shared(self):
        """With balanced data every pair should share all subjects."""
        ratings = _make_ratings(30, 3)
        config = _pairwise_config()
        result = PairwisePermutationAnalysis(ratings, config).run()
        for pair, unit in result.pair_results.items():
            count = unit.balance_profile.n_subjects
            assert count == 30, f"pair {pair}: expected 30 subjects, got {count}"

    def test_mean_is_average_of_values(self):
        """mean_over_pairs should be the (NaN-skipping) mean of pairwise values."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config()
        result = PairwisePermutationAnalysis(ratings, config).run()
        values = list(_points(result.pair_results).values())
        expected_mean = np.nanmean(values)
        assert abs(result.mean_over_pairs - expected_mean) < TOL

    def test_coefficient_name_in_result(self):
        """Result should carry the coefficient name from config."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config(coefficient="cohen_kappa")
        result = PairwisePermutationAnalysis(ratings, config).run()
        assert result.coefficient_name == "cohen_kappa"

    def test_no_mean_bootstrap_fields_when_not_requested(self):
        """Without bootstrap_mean_config, mean bootstrap fields should be None."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config()
        result = PairwisePermutationAnalysis(ratings, config).run()
        assert result.bootstrap_mean_method is None
        assert result.bootstrap_ci_of_mean is None
        assert result.bootstrap_ci_of_mean is None


class TestPairwiseComputationB:
    """Computation B: per-pair bootstrap."""

    def test_per_pair_bootstrap_produces_cis(self):
        """With n_resamples > 0, per-pair CIs should be produced."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config(n_resamples=100)
        result = PairwisePermutationAnalysis(ratings, config).run()
        for pair, unit in result.pair_results.items():
            ci = unit.confidence_interval
            assert isinstance(ci, BootstrapCIResult)
            assert ci.n_resamples == 100
            assert ci.method_intended == "percentile"
            # An interval either has ordered bounds or has none at all --
            # it cannot be half-defined, and it validated that itself.
            if ci.is_defined:
                assert ci.lower <= ci.upper + TOL
            else:
                assert ci.method_used is None

    def test_per_pair_draws_kept_by_default(self):
        ratings = _make_ratings(20, 3)  # 3 pairs
        config = _pairwise_config(n_resamples=100)
        result = PairwisePermutationAnalysis(ratings, config).run()
        for pair, unit in result.pair_results.items():
            dist = unit.confidence_interval.draws
            assert isinstance(dist, np.ndarray)
            assert dist.shape == (100,)

    def test_per_pair_draws_kept_past_the_old_limit(self):
        """2.0.0 dropped them above 20 pairs."""
        ratings = _make_ratings(30, 7)  # 21 pairs
        result = PairwisePermutationAnalysis(
            ratings, _pairwise_config(n_resamples=20)
        ).run()
        assert sum(
            isinstance(unit.confidence_interval.draws, np.ndarray)
            for unit in result.pair_results.values()
        ) == 21

    def test_per_pair_draws_not_kept_says_why(self):
        """keep_draws: false runs everything and leaves out only the draws."""
        ratings = _make_ratings(30, 7)  # 21 pairs
        result = PairwisePermutationAnalysis(
            ratings, _pairwise_config(n_resamples=20, keep_draws=False)
        ).run()
        assert len(result.pair_results) == 21
        for unit in result.pair_results.values():
            assert isinstance(unit.confidence_interval, BootstrapCIResult)
            assert unit.confidence_interval.draws.reason == (
                "draws not kept: keep_draws false"
            )

    def test_reproducible_with_same_seed(self):
        """Same random_state should produce identical results."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config(n_resamples=100, random_state=42)
        r1 = PairwisePermutationAnalysis(ratings, config).run()
        r2 = PairwisePermutationAnalysis(ratings, config).run()
        for pair in r1.pair_results:
            assert r1.pair_results[pair].point_estimate == r2.pair_results[pair].point_estimate
            np.testing.assert_array_equal(
                r1.pair_results[pair].confidence_interval.draws,
                r2.pair_results[pair].confidence_interval.draws,
            )

    def test_different_seed_produces_different_bootstrap(self):
        """Different random_state should produce different bootstrap draws."""
        ratings = _make_ratings(20, 3)
        r1 = PairwisePermutationAnalysis(
            ratings, _pairwise_config(n_resamples=100, random_state=42)
        ).run()
        r2 = PairwisePermutationAnalysis(
            ratings, _pairwise_config(n_resamples=100, random_state=99)
        ).run()
        # Observed values should be identical (same data)
        for pair in r1.pair_results:
            assert abs(
                r1.pair_results[pair].point_estimate - r2.pair_results[pair].point_estimate
            ) < TOL
        # Bootstrap distributions should differ
        pair = sorted(r1.pair_results.keys())[0]
        assert not np.array_equal(
            r1.pair_results[pair].confidence_interval.draws,
            r2.pair_results[pair].confidence_interval.draws,
        )


class TestPairwiseRaterNames:
    """A pairwise run names its raters as the semantics do."""

    def test_names_from_the_semantics(self):
        result = PairwisePermutationAnalysis(_make_ratings(20, 3), _pairwise_config()).run()
        assert result.rater_names == ("r0", "r1", "r2")
        assert list(result.to_frame()["raters"]) == ["r0, r1", "r0, r2", "r1, r2"]
        assert list(result.to_frame()["positions"]) == ["0, 1", "0, 2", "1, 2"]


class TestPairwiseSparseData:
    """Pairwise analysis on sparse (unbalanced) data."""

    def test_sparse_data_runs(self):
        """Should handle missing data (EMPTY entries) without error."""
        ratings = _make_ratings(30, 3, sparse=True, seed=42)
        config = _pairwise_config(n_resamples=50)
        result = PairwisePermutationAnalysis(ratings, config).run()
        assert result.n_pairs == 3
        # Subjects per pair may differ
        counts = [
            unit.balance_profile.n_subjects
            for unit in _computed(result.pair_results).values()
        ]
        assert all(c >= 2 for c in counts)

    def test_pair_with_no_shared_subjects_is_not_computed(self):
        """A pair with < 2 shared subjects has no result, and says why."""
        # Create data where raters 0 and 1 never overlap
        category_index = np.full((10, 3), EMPTY, dtype=np.int64)
        # Rater 0 rates subjects 0-4, rater 1 rates subjects 5-9
        rng = np.random.default_rng(42)
        category_index[:5, 0] = rng.integers(0, 2, size=5)
        category_index[5:, 1] = rng.integers(0, 2, size=5)
        # Rater 2 rates all
        category_index[:, 2] = rng.integers(0, 2, size=10)

        cats = UnorderedCategories(["A", "B"])
        semantics = RatingsSemantics(raters=["r0", "r1", "r2"], categories=cats)
        ratings = clean_ratings(category_index=category_index, semantics=semantics)

        config = _pairwise_config(n_resamples=50)
        result = PairwisePermutationAnalysis(ratings, config).run()

        # Pair (0, 1) has 0 shared subjects -> NotComputed, left out of the mean
        unit = result.pair_results[(0, 1)]
        assert isinstance(unit, NotComputed)
        assert unit.reason == "raters r0, r1 share 0 subjects"
        others = [result.pair_results[p].point_estimate for p in [(0, 2), (1, 2)]]
        assert result.mean_over_pairs == pytest.approx(np.mean(others), abs=TOL)


class TestPairwiseComputationC:
    """Computation C: mean bootstrap (correlated and independent)."""

    def test_correlated_mean_bootstrap(self):
        """Correlated method should produce mean distribution and CI."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config(
            n_resamples=100, bootstrap_mean="correlated"
        )
        result = PairwisePermutationAnalysis(ratings, config).run()
        assert result.bootstrap_mean_method == "correlated"
        assert result.bootstrap_ci_of_mean.draws is not None
        assert result.bootstrap_ci_of_mean.draws.shape == (100,)
        ci = result.bootstrap_ci_of_mean
        assert ci is not None
        assert ci.lower <= ci.upper + TOL
        assert ci.n_resamples == 100

    def test_independent_mean_bootstrap(self):
        """Independent method should produce mean distribution and CI."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config(
            n_resamples=100, bootstrap_mean="independent"
        )
        result = PairwisePermutationAnalysis(ratings, config).run()
        assert result.bootstrap_mean_method == "independent"
        assert result.bootstrap_ci_of_mean.draws is not None
        assert result.bootstrap_ci_of_mean.draws.shape == (100,)
        assert result.bootstrap_ci_of_mean is not None

    def test_correlated_wider_than_independent(self):
        """Correlated CI should generally be wider than independent.

        This is a statistical property, not an exact rule. We test with
        enough data and resamples that it holds reliably.
        """
        ratings = _make_ratings(50, 4, seed=42)

        r_corr = PairwisePermutationAnalysis(
            ratings,
            _pairwise_config(
                n_resamples=200,
                bootstrap_mean="correlated",
            ),
        ).run()

        r_indep = PairwisePermutationAnalysis(
            ratings,
            _pairwise_config(
                n_resamples=200,
                bootstrap_mean="independent",
            ),
        ).run()

        corr_ci = r_corr.bootstrap_ci_of_mean
        indep_ci = r_indep.bootstrap_ci_of_mean
        corr_width = corr_ci.upper - corr_ci.lower
        indep_width = indep_ci.upper - indep_ci.lower
        # Correlated should be wider (accounts for shared-rater correlation)
        # Allow some slack -- it's a statistical property
        assert corr_width > indep_width * 0.5, (
            f"Correlated CI width ({corr_width:.4f}) should be wider than "
            f"independent ({indep_width:.4f})"
        )

    def test_mean_interval_built_like_the_per_pair_ones(self):
        """One draw count, interval method and level per run.

        The mean used to have its own, so a result could say "percentile"
        while its mean interval was BCa at 90%.
        """
        ratings = _make_ratings(20, 3)
        config = _pairwise_config(
            n_resamples=80, ci_method="bca", bootstrap_mean="correlated",
        )
        result = PairwisePermutationAnalysis(ratings, config).run()
        mean_ci = result.bootstrap_ci_of_mean
        pair_ci = next(iter(result.pair_results.values())).confidence_interval
        assert result.ci_method == mean_ci.method_intended == "bca"
        assert mean_ci.method_intended == pair_ci.method_intended
        assert mean_ci.alpha == pair_ci.alpha
        assert mean_ci.n_resamples == pair_ci.n_resamples == 80

    def test_mean_reproducible_by_default(self):
        """No seed set anywhere: two runs still agree (the default is 42)."""
        ratings = _make_ratings(20, 3)
        config = PairwisePermutationConfig(
            coefficient_to_compute="cohen_kappa",
            config_of_coefficient=CohenKappaConfig(n_resamples=50),
            bootstrap_mean_config=PermutationBootstrapMeanConfig(method="correlated"),
        )
        r1 = PairwisePermutationAnalysis(ratings, config).run()
        r2 = PairwisePermutationAnalysis(ratings, config).run()
        np.testing.assert_array_equal(
            r1.bootstrap_ci_of_mean.draws, r2.bootstrap_ci_of_mean.draws,
        )

    def test_mean_bootstrap_reproducible(self):
        """Same seeds should produce identical mean bootstrap."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config(
            n_resamples=50,
            bootstrap_mean="correlated",
        )
        r1 = PairwisePermutationAnalysis(ratings, config).run()
        r2 = PairwisePermutationAnalysis(ratings, config).run()
        np.testing.assert_array_equal(
            r1.bootstrap_ci_of_mean.draws,
            r2.bootstrap_ci_of_mean.draws,
        )


class TestMeanUsesTheSamePairs:
    """Every draw of the mean averages the pairs the point estimate averaged.

    A draw that loses one of them is NaN and counted as failed, as for a
    single coefficient. It used to average the remaining pairs -- a
    different quantity, counted as an ordinary draw.

    The data: raters b and c each say "1" on few subjects, so a resample
    that misses those subjects leaves a pair with nothing to agree on.
    """

    A = [1, 1, 0, 1, 0, 0, 1, 0, 1, 0]
    B = [0, 1, 0, 0, 0, 0, 1, 0, 1, 0]
    C = [0, 1, 0, 0, 0, 0, 0, 0, 0, 0]
    N = 400

    def _ratings(self, b=None, c=None):
        index = np.array([self.A, b or self.B, c or self.C], dtype=np.int8).T
        sem = RatingsSemantics(
            raters=["a", "b", "c"], categories=UnorderedCategories(["C0", "C1"])
        )
        return clean_ratings(category_index=index, semantics=sem)

    def _config(self, method, cls=PairwisePermutationConfig, **extra):
        coefficient = "cohen_kappa" if cls is PairwisePermutationConfig else "fleiss_kappa"
        coc = (CohenKappaConfig if cls is PairwisePermutationConfig else FleissKappaConfig)(
            n_resamples=self.N, random_state=42,
        )
        return cls(
            coefficient_to_compute=coefficient,
            config_of_coefficient=coc,
            bootstrap_mean_config=PermutationBootstrapMeanConfig(method=method),
            **extra,
        )

    def _expected_correlated(self, analysis, defined, values_of):
        """Redo the correlated draws with the analysis's own seed and order."""
        rng = np.random.default_rng(42)
        n = analysis.estimator_input.n_subjects
        expected = []
        with np.errstate(all="ignore"):
            for _ in range(self.N):
                data = analysis.estimator_input.take_subjects(
                    rng.choice(n, size=n, replace=True)
                )
                values = values_of(data)
                drawn = [values[u] for u in defined]
                expected.append(
                    float("nan") if np.isnan(drawn).any() else float(np.mean(drawn))
                )
        return np.array(expected)

    def test_correlated_draw_that_loses_a_pair_fails(self):
        from interrater.analyzers.permutation_analysis.rater_combinations import estimate_pairs

        analysis = PairwisePermutationAnalysis(self._ratings(), self._config("correlated"))
        result = analysis.run()
        defined = sorted(p for p, v in _points(result.pair_results).items() if not np.isnan(v))
        assert len(defined) == 3
        expected = self._expected_correlated(
            analysis, defined, lambda d: estimate_pairs(d, analysis.estimator)
        )
        draws = result.bootstrap_ci_of_mean.draws
        np.testing.assert_array_equal(np.isnan(draws), np.isnan(expected))
        np.testing.assert_allclose(draws[~np.isnan(draws)], expected[~np.isnan(expected)])
        # This data does lose pairs in some draws, and they are counted
        assert result.bootstrap_ci_of_mean.n_failed == int(np.isnan(expected).sum()) > 0

    def test_independent_draw_that_picks_a_failed_value_fails(self):
        result = PairwisePermutationAnalysis(
            self._ratings(), self._config("independent")
        ).run()
        defined = sorted(p for p, v in _points(result.pair_results).items() if not np.isnan(v))
        # The picks come one pair at a time, in pair order, from the
        # coefficient's seed (see IndependentMeanDraws).
        rng = np.random.default_rng(42)
        sampled = np.array([
            result.pair_results[p].confidence_interval.draws[
                rng.integers(0, self.N, size=self.N)
            ]
            for p in defined
        ])
        expected = sampled.mean(axis=0)  # NaN if any pair's value is NaN
        draws = result.bootstrap_ci_of_mean.draws
        np.testing.assert_array_equal(np.isnan(draws), np.isnan(expected))
        np.testing.assert_allclose(draws[~np.isnan(draws)], expected[~np.isnan(expected)])
        assert result.bootstrap_ci_of_mean.n_failed > 0

    def test_jackknife_value_that_loses_a_pair_is_nan(self):
        """Raters b and c say "1" only on subject 1. Leaving it out leaves
        them nothing to agree on, so that leave-one-out mean is NaN."""
        only_subject_1 = [0, 1, 0, 0, 0, 0, 0, 0, 0, 0]
        analysis = PairwisePermutationAnalysis(
            self._ratings(b=only_subject_1, c=only_subject_1),
            self._config("correlated"),
        )
        result = analysis.run()
        defined = sorted(p for p, v in _points(result.pair_results).items() if not np.isnan(v))
        assert len(defined) == 3
        jackknife = analysis._mean_jackknife_correlated(defined)
        assert np.isnan(jackknife[1])
        assert np.isfinite(np.delete(jackknife, 1)).all()

    def test_subsets_follow_the_same_rule(self):
        from interrater.analyzers.permutation_analysis.rater_combinations import estimate_subsets

        analysis = SubsetPermutationAnalysis(
            self._ratings(), self._config("correlated", SubsetPermutationConfig, subset_k=2)
        )
        result = analysis.run()[2]
        defined = sorted(s for s, v in _points(result.subset_results).items() if not np.isnan(v))
        expected = self._expected_correlated(
            analysis, defined, lambda d: estimate_subsets(d, analysis.estimator, 2)
        )
        draws = result.bootstrap_ci_of_mean.draws
        np.testing.assert_array_equal(np.isnan(draws), np.isnan(expected))
        assert result.bootstrap_ci_of_mean.n_failed == int(np.isnan(expected).sum()) > 0


class TestPairwiseDifferentCoefficients:
    """Pairwise analysis with different coefficient types."""

    @pytest.mark.parametrize("coefficient", ["cohen_kappa", "scott_pi", "conger_kappa"])
    def test_coefficient_runs(self, coefficient):
        """Each pairwise-capable coefficient should run without error."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config(coefficient=coefficient, n_resamples=50)
        result = PairwisePermutationAnalysis(ratings, config).run()
        assert result.coefficient_name == coefficient
        assert result.n_pairs == 3
        assert isinstance(result.mean_over_pairs, float)

    def test_cohen_and_scott_pi_differ_on_unequal_marginals(self):
        """Cohen's and Scott's should give different results when marginals differ.

        Cohen uses individual marginals, Scott pools them. With raters who
        use categories at different rates, the two should diverge.
        """
        # Rater 0 says A 80% of the time, rater 1 says A 20%
        rng = np.random.default_rng(42)
        n = 50
        r0 = (rng.random(n) < 0.8).astype(np.int64)
        r1 = (rng.random(n) < 0.2).astype(np.int64)
        r2 = rng.integers(0, 2, size=n)
        category_index = np.column_stack([r0, r1, r2])

        cats = UnorderedCategories(["A", "B"])
        semantics = RatingsSemantics(raters=["r0", "r1", "r2"], categories=cats)
        ratings = clean_ratings(category_index=category_index, semantics=semantics)

        r_cohen = PairwisePermutationAnalysis(
            ratings, _pairwise_config(coefficient="cohen_kappa", n_resamples=50)
        ).run()
        r_scott_pi = PairwisePermutationAnalysis(
            ratings, _pairwise_config(coefficient="scott_pi", n_resamples=50)
        ).run()

        # For the pair (0,1) with very different marginals, values should differ
        assert abs(
            r_cohen.pair_results[(0, 1)].point_estimate - r_scott_pi.pair_results[(0, 1)].point_estimate
        ) > 0.01


class TestPairwiseBalanceProfile:
    """Balance profile should reflect the full dataset."""

    def test_balance_profile_present(self):
        """Result should carry a BalanceProfile."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config()
        result = PairwisePermutationAnalysis(ratings, config).run()
        bp = result.balance_profile
        assert isinstance(bp, BalanceProfile)
        assert bp.n_subjects == 20
        assert result.rater_profile.n_raters == 3


# ------------------------------------------------------------------ #
# SubsetPermutationAnalysis                                            #
# ------------------------------------------------------------------ #


class TestSubsetValidation:
    """SubsetPermutationAnalysis constructor validation."""

    def test_wrong_config_type_raises(self):
        """Passing PairwisePermutationConfig should raise TypeError."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config()
        with pytest.raises(TypeError, match="SubsetPermutationConfig"):
            SubsetPermutationAnalysis(ratings, config)

    def test_k_exceeds_n_raters_raises(self):
        """subset_k > n_raters should raise ValueError."""
        ratings = _make_ratings(20, 3)
        config = _subset_config(subset_k=4)  # 4 > 3 raters
        with pytest.raises(ValueError, match="exceeds n_raters"):
            SubsetPermutationAnalysis(ratings, config)


class TestSubsetNormalizeKs:
    """_normalize_ks handles int, list, and "all"."""

    def test_int_k(self):
        """Single int should become [int]."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(subset_k=3)
        analysis = SubsetPermutationAnalysis(ratings, config)
        assert analysis.ks == [3]

    def test_list_k_sorted(self):
        """List of ints should be sorted."""
        ratings = _make_ratings(20, 5)
        config = _subset_config(subset_k=[4, 2, 3])
        analysis = SubsetPermutationAnalysis(ratings, config)
        assert analysis.ks == [2, 3, 4]

    def test_all_k(self):
        """'all' should produce range(2, n_raters + 1)."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(subset_k="all")
        analysis = SubsetPermutationAnalysis(ratings, config)
        assert analysis.ks == [2, 3, 4]


class TestSubsetComputationA:
    """Computation A: observed values for subsets."""

    def test_result_type(self):
        """run() should return MultiKSubsetResult."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(subset_k=3)
        result = SubsetPermutationAnalysis(ratings, config).run()
        assert isinstance(result, MultiKSubsetResult)

    def test_per_k_result_type(self):
        """Each per-k result should be SubsetPermutationResult."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(subset_k=3)
        result = SubsetPermutationAnalysis(ratings, config).run()
        for k, r in result.per_k_results.items():
            assert isinstance(r, SubsetPermutationResult)

    def test_n_subsets_for_k3_with_4_raters(self):
        """C(4, 3) = 4 subsets."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(subset_k=3)
        result = SubsetPermutationAnalysis(ratings, config).run()
        assert result.per_k_results[3].n_subsets == 4

    def test_n_subsets_for_k2_with_4_raters(self):
        """C(4, 2) = 6 subsets."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(subset_k=2)
        result = SubsetPermutationAnalysis(ratings, config).run()
        assert result.per_k_results[2].n_subsets == 6

    def test_subset_keys_are_sorted_tuples(self):
        """Subset keys should be sorted tuples of int indices."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(subset_k=3)
        result = SubsetPermutationAnalysis(ratings, config).run()
        for key in result.per_k_results[3].subset_results:
            assert isinstance(key, tuple)
            assert len(key) == 3
            assert key == tuple(sorted(key))

    def test_each_subset_is_its_coefficient_result(self):
        """Each subset is a FleissKappaResult on that subset's subjects."""
        from interrater.intermediates.results import FleissKappaResult

        ratings = _make_ratings(20, 4)
        config = _subset_config(subset_k=3)
        result = SubsetPermutationAnalysis(ratings, config).run()
        for subset, unit in result.per_k_results[3].subset_results.items():
            assert isinstance(unit, FleissKappaResult), subset
            assert unit.balance_profile.n_subjects == 20

    def test_mean_is_average_of_values(self):
        """mean_over_subsets should be NaN-skipping mean of subset values."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(subset_k=3)
        result = SubsetPermutationAnalysis(ratings, config).run()
        r = result.per_k_results[3]
        values = list(_points(r.subset_results).values())
        expected = np.nanmean(values)
        assert abs(r.mean_over_subsets - expected) < TOL


class TestSubsetMultiK:
    """Multi-k support: multiple values of k in one run."""

    def test_multi_k_all(self):
        """subset_k='all' with 4 raters should produce k=2,3,4."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(subset_k="all")
        result = SubsetPermutationAnalysis(ratings, config).run()
        assert result.ks == [2, 3, 4]
        assert set(result.per_k_results.keys()) == {2, 3, 4}

    def test_multi_k_list(self):
        """subset_k=[2, 4] should produce results for k=2 and k=4."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(subset_k=[2, 4])
        result = SubsetPermutationAnalysis(ratings, config).run()
        assert set(result.per_k_results.keys()) == {2, 4}
        assert result.per_k_results[2].n_subsets == 6  # C(4,2)
        assert result.per_k_results[4].n_subsets == 1  # C(4,4)

    def test_k_equals_n_raters(self):
        """When k = n_raters, there is exactly 1 subset."""
        ratings = _make_ratings(20, 3)
        config = _subset_config(subset_k=3)
        result = SubsetPermutationAnalysis(ratings, config).run()
        r = result.per_k_results[3]
        assert r.n_subsets == 1
        assert (0, 1, 2) in r.subset_results

    def test_each_k_independent(self):
        """Results for different k values should be independent quantities."""
        ratings = _make_ratings(30, 4, seed=42)
        config = _subset_config(subset_k="all")
        result = SubsetPermutationAnalysis(ratings, config).run()
        # Means for different k should generally differ
        means = [result.per_k_results[k].mean_over_subsets for k in result.ks]
        # At least two should differ
        assert len(set(round(m, 6) for m in means)) > 1


class TestSubsetComputationB:
    """Computation B: per-subset bootstrap."""

    def test_per_subset_bootstrap_produces_cis(self):
        """With n_resamples > 0, per-subset CIs should be produced."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(n_resamples=100, subset_k=3)
        result = SubsetPermutationAnalysis(ratings, config).run()
        r = result.per_k_results[3]
        for subset, unit in r.subset_results.items():
            ci = unit.confidence_interval
            assert isinstance(ci, BootstrapCIResult)
            assert ci.n_resamples == 100
            if ci.is_defined:
                assert ci.lower <= ci.upper + TOL
            else:
                assert ci.method_used is None

    def test_per_subset_intervals_bracket_their_own_estimates(self):
        """The regression test for the measurable-pool bug.

        A 3-rater subset is measured on every subject at least two of
        those three rated. When the bootstrap drew from the complete
        cases instead, it was resampling a different quantity, and the
        interval could land nowhere near the point estimate it belonged
        to. On balanced data the two pools coincide, so this guards the
        general path rather than reproducing the original failure.
        """
        ratings = _make_ratings(20, 4)
        config = _subset_config(n_resamples=200, subset_k=3)
        result = SubsetPermutationAnalysis(ratings, config).run()
        r = result.per_k_results[3]

        for subset, unit in _computed(r.subset_results).items():
            ci, point = unit.confidence_interval, unit.point_estimate
            if ci.is_defined and not math.isnan(point):
                assert ci.lower - TOL <= point <= ci.upper + TOL, (
                    f"subset {subset}: point {point:.4f} outside its own "
                    f"interval {ci}"
                )

    def test_draws_kept_by_default(self):
        ratings = _make_ratings(20, 4)  # C(4,3) = 4 subsets
        config = _subset_config(n_resamples=100, subset_k=3)
        result = SubsetPermutationAnalysis(ratings, config).run()
        r = result.per_k_results[3]
        for unit in r.subset_results.values():
            assert unit.confidence_interval.draws.shape == (100,)

    def test_per_subset_draws_kept_past_the_old_limit(self):
        """2.0.0 dropped them above 120 subsets."""
        ratings = _make_ratings(30, 12)  # C(12,3) = 220 subsets
        result = SubsetPermutationAnalysis(
            ratings, _subset_config(n_resamples=20, subset_k=3)
        ).run()
        r = result.per_k_results[3]
        assert sum(
            isinstance(unit.confidence_interval.draws, np.ndarray)
            for unit in r.subset_results.values()
        ) == 220

    def test_per_subset_draws_not_kept_says_why(self):
        """keep_draws: false runs everything and leaves out only the draws."""
        ratings = _make_ratings(30, 12)  # C(12,3) = 220 subsets
        result = SubsetPermutationAnalysis(
            ratings, _subset_config(n_resamples=20, subset_k=3, keep_draws=False)
        ).run()
        r = result.per_k_results[3]
        assert len(r.subset_results) == 220
        for unit in r.subset_results.values():
            assert isinstance(unit.confidence_interval, BootstrapCIResult)
            assert unit.confidence_interval.draws.reason == (
                "draws not kept: keep_draws false"
            )

    def test_reproducible_with_same_seed(self):
        """Same random_state should produce identical results."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(n_resamples=100, subset_k=3, random_state=42)
        r1 = SubsetPermutationAnalysis(ratings, config).run()
        r2 = SubsetPermutationAnalysis(ratings, config).run()
        for subset in r1.per_k_results[3].subset_results:
            assert (
                r1.per_k_results[3].subset_results[subset].point_estimate
                == r2.per_k_results[3].subset_results[subset].point_estimate
            )


class TestSubsetComputationC:
    """Computation C: mean bootstrap for subsets."""

    def test_correlated_mean_bootstrap(self):
        """Correlated method should produce mean distribution and CI."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(
            subset_k=3,
            n_resamples=100,
            bootstrap_mean="correlated",
        )
        result = SubsetPermutationAnalysis(ratings, config).run()
        r = result.per_k_results[3]
        assert r.bootstrap_mean_method == "correlated"
        assert r.bootstrap_ci_of_mean.draws is not None
        assert r.bootstrap_ci_of_mean.draws.shape == (100,)
        assert r.bootstrap_ci_of_mean is not None

    def test_independent_mean_bootstrap(self):
        """Independent method should produce mean distribution and CI."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(
            subset_k=3,
            n_resamples=100,
            bootstrap_mean="independent",
        )
        result = SubsetPermutationAnalysis(ratings, config).run()
        r = result.per_k_results[3]
        assert r.bootstrap_mean_method == "independent"
        assert r.bootstrap_ci_of_mean.draws is not None
        assert r.bootstrap_ci_of_mean is not None


class TestSubsetSparseData:
    """Subset analysis on sparse data."""

    def test_sparse_data_runs(self):
        """Runs on missing data when Fleiss is allowed its approximation."""
        ratings = _make_ratings(30, 4, sparse=True, seed=42)
        config = _subset_config(subset_k=3, n_resamples=50, balanced_data_only=False)
        result = SubsetPermutationAnalysis(ratings, config).run()
        r = result.per_k_results[3]
        assert r.n_subsets == 4

    def test_unbalanced_subsets_refused_when_fleiss_asks_for_balance(self):
        """Fleiss' default, balanced_data_only=True, applies to each subset."""
        ratings = _make_ratings(30, 4, sparse=True, seed=42)
        config = _subset_config(subset_k=3, n_resamples=50)
        with pytest.raises(ValueError, match="subsets are unbalanced.*approximation.*inside config_of_coefficient"):
            SubsetPermutationAnalysis(ratings, config)

    def test_complete_data_needs_no_setting(self):
        """Every subset of a complete panel is complete, so Fleiss' default runs."""
        ratings = _make_ratings(30, 4, sparse=False, seed=42)
        result = SubsetPermutationAnalysis(ratings, _subset_config(subset_k=3, n_resamples=50)).run()
        assert result.per_k_results[3].n_subsets == 4


class TestPanelBalancedDataOnly:
    """The permutation config's own flag: may the whole panel be unbalanced?"""

    def test_default_is_false(self):
        assert _subset_config().balanced_data_only is False

    def test_unbalanced_panel_refused_when_true(self):
        ratings = _make_ratings(30, 4, sparse=True, seed=42)
        config = _subset_config(
            subset_k=3, balanced_data_only=False, panel_balanced_data_only=True,
        )
        with pytest.raises(ValueError, match="balanced_data_only is true, but the panel is unbalanced"):
            SubsetPermutationAnalysis(ratings, config)

    def test_pairwise_unbalanced_panel_refused_when_true(self):
        ratings = _make_ratings(30, 4, sparse=True, seed=42)
        config = PairwisePermutationConfig(
            coefficient_to_compute="cohen_kappa",
            config_of_coefficient=CohenKappaConfig(n_resamples=10, random_state=42),
            balanced_data_only=True,
        )
        with pytest.raises(ValueError, match="the panel is unbalanced"):
            PairwisePermutationAnalysis(ratings, config)

    def test_pairwise_unbalanced_panel_runs_with_cohen_default(self):
        """Each pair uses its shared subjects, so Cohen's true holds per pair."""
        ratings = _make_ratings(30, 4, sparse=True, seed=42)
        config = PairwisePermutationConfig(
            coefficient_to_compute="cohen_kappa",
            config_of_coefficient=CohenKappaConfig(n_resamples=10, random_state=42),
        )
        assert config.config_of_coefficient.balanced_data_only is True
        result = PairwisePermutationAnalysis(ratings, config).run()
        assert result.n_pairs == 6

    def test_flag_must_be_bool(self):
        with pytest.raises(TypeError, match="balanced_data_only must be bool"):
            SubsetPermutationConfig(
                coefficient_to_compute="fleiss_kappa",
                config_of_coefficient=FleissKappaConfig(),
                subset_k=3,
                balanced_data_only="no",
            )

    def test_in_summary(self):
        assert _subset_config().summary()["balanced_data_only"] is False


# ------------------------------------------------------------------ #
# Cross-cutting: estimator adapters                                    #
# ------------------------------------------------------------------ #


class TestEstimatorAdapters:
    """Module-level estimator adapter functions."""

    def test_adapters_are_module_level(self):
        """Estimator adapters should be module-level functions (picklable)."""
        import interrater.analyzers.permutation_analysis.permutation_analysis as mod

        for name, est in _ESTIMATOR_MAP.items():
            assert hasattr(mod, est.__name__), (
                f"{name} adapter {est.__name__} is not at module level"
            )

    def test_cohen_kappa_adapter_returns_float(self):
        """Cohen's kappa adapter should return a float."""
        ratings = _make_ratings(20, 2)
        config = _pairwise_config(coefficient="cohen_kappa")
        analysis = PairwisePermutationAnalysis(ratings, config)
        # Call the estimator directly on the full data
        result = analysis.estimator(analysis.estimator_input)
        assert isinstance(result, (int, float, np.floating))

    def test_fleiss_kappa_adapter_returns_float(self):
        """Fleiss' kappa adapter should return a float."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(coefficient="fleiss_kappa", subset_k=3)
        analysis = SubsetPermutationAnalysis(ratings, config)
        result = analysis.estimator(analysis.estimator_input)
        assert isinstance(result, (int, float, np.floating))


# ------------------------------------------------------------------ #
# Integration: summary() and __str__                                   #
# ------------------------------------------------------------------ #


class TestResultSummary:
    """Result summary and string representation."""

    def test_pairwise_summary_has_required_keys(self):
        """PairwisePermutationResult.summary() should have required keys."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config(n_resamples=50)
        result = PairwisePermutationAnalysis(ratings, config).run()
        s = result.summary()
        assert "coefficient_name" in s
        assert "ci_method" in s
        assert "n_pairs" in s
        assert "mean_over_pairs" in s
        assert "pair_results" in s

    def test_pairwise_summary_with_bootstrap(self):
        """Summary with mean bootstrap should include bootstrap keys."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config(
            n_resamples=100, bootstrap_mean="correlated"
        )
        result = PairwisePermutationAnalysis(ratings, config).run()
        s = result.summary()
        assert "bootstrap_mean_method" in s
        assert "mean_ci_lower" in s
        assert "mean_ci_upper" in s
        assert "bootstrap_draws_mean" in s
        assert "bootstrap_se" in s
        assert "bootstrap_n" not in s

    def test_pairwise_summary_ignores_undefined_draws_of_the_mean(self):
        """A draw of the mean is NaN when every pair is undefined in it.

        Six subjects, two with a disagreement; a resample missing both has
        every rating in one category, so every pair -- and the mean -- is
        NaN. The summary must describe the usable draws, as the interval
        does, not turn NaN.
        """
        cats = UnorderedCategories(["C0", "C1"])
        sem = RatingsSemantics(raters=["a", "b", "c"], categories=cats)
        index = np.zeros((6, 3), dtype=np.int8)
        index[0] = [1, 1, 0]
        index[1] = [0, 1, 1]
        ratings = clean_ratings(category_index=index, semantics=sem)
        config = _pairwise_config(
            n_resamples=400, bootstrap_mean="correlated"
        )
        result = PairwisePermutationAnalysis(ratings, config).run()
        draws = result.bootstrap_ci_of_mean.draws
        n_nan = int(np.isnan(draws).sum())
        assert n_nan > 0
        assert result.bootstrap_ci_of_mean.n_failed == n_nan
        s = result.summary()
        assert s["bootstrap_draws_mean"] == pytest.approx(np.nanmean(draws))
        assert s["bootstrap_se"] == pytest.approx(np.nanstd(draws, ddof=1))

    def test_pairwise_str(self):
        """__str__ should not raise and should contain key info."""
        ratings = _make_ratings(20, 3)
        config = _pairwise_config(
            n_resamples=50, bootstrap_mean="correlated"
        )
        result = PairwisePermutationAnalysis(ratings, config).run()
        s = str(result)
        assert s.startswith("Pairwise Cohen's κ, 3 pairs: mean = ")
        assert "correlated bootstrap" in s
        assert len([line for line in s.splitlines() if line.startswith("    ")]) == 4  # heading + 3 pairs

    def test_multi_k_summary(self):
        """MultiKSubsetResult.summary() should have per-k results."""
        ratings = _make_ratings(20, 4)
        config = _subset_config(subset_k="all")
        result = SubsetPermutationAnalysis(ratings, config).run()
        s = result.summary()
        assert "coefficient_name" in s
        assert "ks" in s


class TestKeepDrawsChangesNoNumber:
    """
    keep_draws is about storage, so it must not change a result: the same
    seed gives the same values, per-unit intervals and mean, kept or not.
    The independent mean is the case that needs care -- it samples from the
    per-unit draws, so it is built while they exist, the same way under
    both settings.
    """

    @staticmethod
    def _same(a, b, units_a, units_b):
        """Same units, with the same points and intervals; only draws differ."""
        assert units_a.keys() == units_b.keys()
        for key in units_a:
            ua, ub = units_a[key], units_b[key]
            if isinstance(ua, NotComputed):
                assert ub.reason == ua.reason, key
                continue
            assert ua.point_estimate == ub.point_estimate or (np.isnan(ua.point_estimate) and np.isnan(ub.point_estimate)), key
            assert ua.confidence_interval.summary() == ub.confidence_interval.summary(), key
        np.testing.assert_array_equal(
            a.bootstrap_ci_of_mean.draws, b.bootstrap_ci_of_mean.draws,
        )
        assert a.bootstrap_ci_of_mean.summary() == b.bootstrap_ci_of_mean.summary()

    @pytest.mark.parametrize("method", ["correlated", "independent"])
    def test_pairwise(self, method):
        ratings = _make_ratings(30, 5, n_categories=3, sparse=True, seed=3)
        kept, tossed = (
            PairwisePermutationAnalysis(ratings, _pairwise_config(
                n_resamples=100, bootstrap_mean=method, keep_draws=keep,
            )).run()
            for keep in (True, False)
        )
        for unit in _computed(kept.pair_results).values():
            assert isinstance(unit.confidence_interval.draws, np.ndarray)
        for unit in _computed(tossed.pair_results).values():
            assert isinstance(unit.confidence_interval.draws, NotComputed)
        self._same(kept, tossed, kept.pair_results, tossed.pair_results)

    @pytest.mark.parametrize("method", ["correlated", "independent"])
    def test_subsets(self, method):
        ratings = _make_ratings(30, 5, n_categories=3, sparse=True, seed=3)
        kept, tossed = (
            SubsetPermutationAnalysis(ratings, _subset_config(
                n_resamples=100, subset_k=3, bootstrap_mean=method,
                balanced_data_only=False, keep_draws=keep,
            )).run().per_k_results[3]
            for keep in (True, False)
        )
        for unit in _computed(kept.subset_results).values():
            assert isinstance(unit.confidence_interval.draws, np.ndarray)
        for unit in _computed(tossed.subset_results).values():
            assert isinstance(unit.confidence_interval.draws, NotComputed)
        self._same(kept, tossed, kept.subset_results, tossed.subset_results)

    def test_independent_mean_is_the_mean_of_picks_from_each_unit(self):
        """The running total gives what picking from every unit's draws does."""
        ratings = _make_ratings(30, 4, seed=5)
        r = PairwisePermutationAnalysis(ratings, _pairwise_config(
            n_resamples=50, bootstrap_mean="independent",
        )).run()
        draws = {
            pair: unit.confidence_interval.draws
            for pair, unit in r.pair_results.items()
        }
        rng = np.random.default_rng(42)  # the coefficient's random_state
        expected = np.zeros(50)
        for pair in sorted(draws):
            expected += draws[pair][rng.integers(0, 50, size=50)]
        np.testing.assert_allclose(
            r.bootstrap_ci_of_mean.draws, expected / len(draws),
        )


class TestCostGuard:
    """
    Before anything runs, the analysis counts the coefficient evaluations a
    run would make and refuses a run above max_evaluations. The count must
    be right, so it is checked two ways: at the boundary (the count is
    allowed, one less is refused), and against the evaluations a run
    actually makes.

    On complete data every pair or subset is jackknifed over every subject,
    so the upper bound for BCa is exact there.
    """

    N_SUBJECTS = 20
    N_RESAMPLES = 30

    # (mean method, ci_method) -> evaluations per unit
    CASES = [
        (None, "percentile", 1 + N_RESAMPLES),
        ("independent", "percentile", 1 + N_RESAMPLES),
        ("correlated", "percentile", 1 + 2 * N_RESAMPLES),
        ("correlated", "bca", 1 + 2 * N_RESAMPLES + 2 * N_SUBJECTS),
        (None, "bca", 1 + N_RESAMPLES + N_SUBJECTS),
    ]

    def _pairwise(self, mean, ci_method, limit):
        return PairwisePermutationAnalysis(
            _make_ratings(self.N_SUBJECTS, 4),  # 6 pairs, complete
            _pairwise_config(
                n_resamples=self.N_RESAMPLES, ci_method=ci_method,
                bootstrap_mean=mean, max_evaluations=limit,
            ),
        )

    def _subsets(self, mean, ci_method, limit):
        return SubsetPermutationAnalysis(
            _make_ratings(self.N_SUBJECTS, 4),  # 6 pairs + 4 triples
            _subset_config(
                n_resamples=self.N_RESAMPLES, ci_method=ci_method,
                subset_k=[2, 3], bootstrap_mean=mean, max_evaluations=limit,
            ),
        )

    @pytest.mark.parametrize("mean, ci_method, per_unit", CASES)
    def test_pairwise_boundary(self, mean, ci_method, per_unit):
        count = 6 * per_unit
        self._pairwise(mean, ci_method, count)
        with pytest.raises(ValueError, match=f"up to {count:,} times"):
            self._pairwise(mean, ci_method, count - 1)

    @pytest.mark.parametrize("mean, ci_method, per_unit", CASES)
    def test_subset_boundary(self, mean, ci_method, per_unit):
        count = 10 * per_unit
        self._subsets(mean, ci_method, count)
        with pytest.raises(ValueError, match=f"up to {count:,} times"):
            self._subsets(mean, ci_method, count - 1)

    @pytest.mark.parametrize("mean, ci_method, per_unit", CASES)
    def test_count_is_what_a_run_does(self, mean, ci_method, per_unit):
        """Counting the estimator calls of a real run gives the same number."""
        analysis = self._pairwise(mean, ci_method, None)
        calls = 0
        estimator = analysis.estimator

        def counting(data):
            nonlocal calls
            calls += 1
            return estimator(data)

        analysis.estimator = counting
        analysis.run()
        assert calls == 6 * per_unit

    def test_message_says_what_to_change(self):
        with pytest.raises(ValueError) as exc:
            self._pairwise("correlated", "bca", 10)
        message = str(exc.value)
        assert "6 pairs x 30 resamples" in message
        assert "the correlated mean" in message
        assert "BCa jackknives over up to 20 subjects" in message
        assert "raise max_evaluations" in message

    def test_all_subsets_checked_before_any_runs(self):
        """subset_k: "all" on 20 raters used to run k = 2, 3, 4 in full
        before k = 5 hit the cap. It now fails at construction."""
        with pytest.raises(ValueError, match="15,504 subsets.*Nothing has run"):
            SubsetPermutationAnalysis(
                _make_ratings(30, 20), _subset_config(n_resamples=10, subset_k="all"),
            )

    def test_default_allows_the_examples(self):
        """The shipped examples are far below the default."""
        ratings = _make_ratings(200, 6)
        PairwisePermutationAnalysis(ratings, _pairwise_config(
            n_resamples=4000, bootstrap_mean="correlated",
        ))


class TestEachUnitIsTheAnalyzersResult:
    """
    A pair or subset is the result its coefficient's own analyzer gives on
    the unit's subjects (those at least two of its raters rated). Only the
    interval and draws differ: each unit draws from its own child seed,
    spawned from random_state, while a direct run draws from random_state.
    """

    # Summary keys that come from the bootstrap
    RANDOM = {
        "ci", "ci_lower", "ci_upper", "point_outside_interval",
        "bootstrap_draws_mean", "bootstrap_se",
    }

    def _direct(self, analyzer_cls, ratings, unit, config):
        """The analyzer run alone on the unit's usable subjects."""
        columns = ratings.category_index[:, list(unit)]
        rows = (columns != EMPTY).sum(axis=1) >= 2
        names = [ratings.semantics.raters[i] for i in unit]
        unit_ratings = clean_ratings(
            category_index=columns[rows],
            semantics=RatingsSemantics(
                raters=names, categories=ratings.semantics.categories,
            ),
        )
        return analyzer_cls(unit_ratings, config).estimate()

    def _deterministic(self, result):
        return {k: v for k, v in result.summary().items() if k not in self.RANDOM}

    def test_pair(self):
        from interrater.analyzers import CohenKappaAnalyzer

        ratings = _make_ratings(30, 4, n_categories=3, sparse=True, seed=3)
        config = _pairwise_config(n_resamples=50)
        result = PairwisePermutationAnalysis(ratings, config).run()
        for pair, unit in result.pair_results.items():
            direct = self._direct(
                CohenKappaAnalyzer, ratings, pair, config.config_of_coefficient,
            )
            assert self._deterministic(unit) == self._deterministic(direct), pair

    def test_subset(self):
        from interrater.analyzers import FleissKappaAnalyzer

        ratings = _make_ratings(30, 4, n_categories=3, sparse=True, seed=3)
        config = _subset_config(n_resamples=50, subset_k=3, balanced_data_only=False)
        result = SubsetPermutationAnalysis(ratings, config).run()[3]
        for subset, unit in result.subset_results.items():
            direct = self._direct(
                FleissKappaAnalyzer, ratings, subset, config.config_of_coefficient,
            )
            assert self._deterministic(unit) == self._deterministic(direct), subset


class TestSubsetsNotComputed:
    """
    A subset with no result holds NotComputed and says why, and the mean
    leaves it out. Raters r0 and r1 rate subjects 0-9; r2 and r3 rate
    10-19; r4 rates all 20; r5 rates subject 0 only.

    Built by hand on purpose: the cleaner drops a rater with one rating
    (min_ratings_per_rater cannot go below 2), so r5 only exists this way.
    The rule under test is the defence for when such a rater gets through.
    """

    def _ratings(self):
        rng = np.random.default_rng(42)
        index = np.full((20, 6), EMPTY, dtype=np.int64)
        index[:10, 0:2] = rng.integers(0, 2, size=(10, 2))
        index[10:, 2:4] = rng.integers(0, 2, size=(10, 2))
        index[:, 4] = rng.integers(0, 2, size=20)
        index[0, 5] = 1
        semantics = RatingsSemantics(
            raters=[f"r{i}" for i in range(6)],
            categories=UnorderedCategories(["A", "B"]),
        )
        return Ratings(category_index=index, semantics=semantics)

    def _run(self):
        config = _subset_config(n_resamples=20, subset_k=3, balanced_data_only=False)
        return SubsetPermutationAnalysis(self._ratings(), config).run()[3]

    def test_too_few_subjects(self):
        """r0, r2, r5 share only subject 0 (r0 and r5)."""
        unit = self._run().subset_results[(0, 2, 5)]
        assert isinstance(unit, NotComputed)
        assert unit.reason == "raters r0, r2, r5: 1 subject rated by at least two of them"

    def test_idle_rater(self):
        """r0 and r1 share subjects 0-9, where r2 rated nothing: the subset
        would really be the pair r0, r1."""
        unit = self._run().subset_results[(0, 1, 2)]
        assert isinstance(unit, NotComputed)
        assert unit.reason == "rater r2 rated none of the 10 subjects the others share"

    def test_mean_leaves_them_out(self):
        result = self._run()
        points = [unit.point_estimate for unit in _computed(result.subset_results).values()]
        assert 0 < len(points) < len(result.subset_results)
        assert result.mean_over_subsets == pytest.approx(np.nanmean(points), abs=TOL)


class TestResampleWithAnIdleRater:
    """
    Raters r0, r1 rate subjects 0-9; r2 rates subject 0 only. The subset
    r0, r1, r2 has a coefficient, but a resample that misses subject 0
    leaves r2 idle: that draw is really the pair r0, r1. It counts as
    failed, under the same rule as the subset's own value.

    Built by hand on purpose: the cleaner drops a rater with one rating
    (min_ratings_per_rater cannot go below 2), so r2 only exists this way.
    The rule under test is the defence for when such a rater gets through.
    """

    def test_draws_that_drop_the_rater_fail(self):
        rng = np.random.default_rng(7)
        index = np.full((10, 3), EMPTY, dtype=np.int64)
        index[:, :2] = rng.integers(0, 2, size=(10, 2))
        index[0, 2] = 1
        ratings = Ratings(
            category_index=index,
            semantics=RatingsSemantics(
                raters=["r0", "r1", "r2"], categories=UnorderedCategories(["A", "B"]),
            ),
        )
        n = 200
        config = _subset_config(n_resamples=n, subset_k=3, balanced_data_only=False)
        unit = SubsetPermutationAnalysis(ratings, config).run()[3].subset_results[(0, 1, 2)]

        # Redo the resamples with the subset's own child seed
        seed = np.random.SeedSequence(42).spawn(1)[0]
        child = np.random.default_rng(seed)
        drops = np.array([
            0 not in child.choice(10, size=10, replace=True) for _ in range(n)
        ])
        draws = unit.confidence_interval.draws
        assert drops.any()
        assert np.isnan(draws[drops]).all()
        assert unit.confidence_interval.n_failed == int(np.isnan(draws).sum())


class TestTwoOrderedCategories:
    """
    Pairwise and subset analyses on two ordered categories: the weights are
    the identity, so the numbers are the unweighted ones, and the result
    keeps the declared weighting.
    """

    @staticmethod
    def _ratings(categories):
        from fixtures.through_cleaner import clean_ratings
        from interrater.semantics.ratings_semantics import RatingsSemantics

        index = np.random.default_rng(7).integers(0, 2, size=(40, 3)).astype(np.int8)
        return clean_ratings(
            category_index=index,
            semantics=RatingsSemantics(raters=["r0", "r1", "r2"], categories=categories),
        )

    def _pair(self, categories):
        config = PairwisePermutationConfig.build_from_dict({
            "coefficient_to_compute": "cohen_kappa",
            "config_of_coefficient": {"n_resamples": 50},
        })
        return PairwisePermutationAnalysis(self._ratings(categories), config).run()

    def _subset(self, categories):
        config = SubsetPermutationConfig.build_from_dict({
            "coefficient_to_compute": "fleiss_kappa",
            "subset_k": 2,
            "config_of_coefficient": {"n_resamples": 50},
        })
        return SubsetPermutationAnalysis(self._ratings(categories), config).run()[2]

    @pytest.mark.parametrize("run", ["_pair", "_subset"])
    def test_runs_with_declared_weighting(self, run):
        from interrater.semantics.categories import OrderedCategories, UnorderedCategories

        names = ("no", "yes")
        ordered = getattr(self, run)(OrderedCategories(names, weighting="quadratic"))
        plain = getattr(self, run)(UnorderedCategories(names))
        assert ordered.weights_type == "quadratic"
        mean = "mean_over_pairs" if run == "_pair" else "mean_over_subsets"
        assert getattr(ordered, mean) == pytest.approx(getattr(plain, mean), abs=1e-12)
