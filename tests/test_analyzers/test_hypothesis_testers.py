"""Tests for analyzers/hypothesis_testers/ and monte_carlo_resampling.

One test file for the sub-package, organized by class, following the
inheritance hierarchy. The testers are built directly from an analyzer and
a hypothesis test config.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy import stats

from fixtures.through_cleaner import clean_ratings
from interrater.analyzers import (
    BrennanPredigerAnalyzer,
    CohenKappaAnalyzer,
    FleissKappaAnalyzer,
    GwetAC1Analyzer,
    KrippendorffAlphaAnalyzer,
    ScottPiAnalyzer,
)
from interrater.analyzers.configs import (
    BrennanPredigerConfig,
    CohenKappaConfig,
    FleissKappaConfig,
    GwetAC1Config,
    KrippendorffAlphaConfig,
    ScottPiConfig,
)
from interrater.analyzers.configs.hypothesis_test_configs import (
    HypothesisTestConfig,
)
from interrater.analyzers.hypothesis_testers import (
    BootstrapWaldTester,
    FixedProbabilityGuessTester,
    HypothesisTester,
    MonteCarloTester,
    NormalTheoryTester,
    ParametricNullTester,
    PermutationTester,
    PoolAndRedistributeTester,
    SimulatedNullTester,
    UniformGuessTester,
    WaldTester,
    WithinRaterShuffleTester,
)
from interrater.analyzers.resampling_functions import (
    fixed_probability_guess,
    uniform_guess,
    within_rater_shuffle,
)
from interrater.contracts import EMPTY, INDEX_DTYPE
from interrater.semantics.categories import (
    OrderedCategories,
    UnorderedCategories,
)
from interrater.semantics.ratings_semantics import RatingsSemantics

LEAVES = {
    "parametric_null": ParametricNullTester,
    "bootstrap_wald": BootstrapWaldTester,
    "within_rater_shuffle": WithinRaterShuffleTester,
    "pool_and_redistribute": PoolAndRedistributeTester,
    "uniform_guess": UniformGuessTester,
    "fixed_probability_guess": FixedProbabilityGuessTester,
}
PROBABILITIES = {"cat0": 0.3, "cat1": 0.7}


def config_for(tester_method, coefficient, **settings):
    data = {"tester_method": tester_method, "n_resamples": 300, **settings}
    if tester_method in ("parametric_null", "bootstrap_wald"):
        data.pop("n_resamples")
    if tester_method == "fixed_probability_guess":
        data.setdefault("probabilities", PROBABILITIES)
    return HypothesisTestConfig.build_from_dict(data, coefficient)


def run(analyzer, tester_method, **settings):
    config = config_for(tester_method, analyzer._COEFFICIENT_KEY, **settings)
    return HypothesisTester.build(analyzer, config).run()


def random_ratings(n_subjects=60, n_raters=3, seed=0, categories=None):
    """Independent, uniformly random ratings, every cell rated."""
    categories = categories or UnorderedCategories(("cat0", "cat1"))
    rng = np.random.default_rng(seed)
    codes = rng.integers(
        0, categories.n_categories, size=(n_subjects, n_raters)
    ).astype(INDEX_DTYPE)
    semantics = RatingsSemantics(raters=n_raters, categories=categories)
    return clean_ratings(codes, semantics)


@pytest.fixture
def cohen(two_rater_ratings):
    return CohenKappaAnalyzer(
        two_rater_ratings, CohenKappaConfig(n_resamples=200)
    )


@pytest.fixture
def fleiss(three_rater_ratings):
    return FleissKappaAnalyzer(
        three_rater_ratings, FleissKappaConfig(n_resamples=200)
    )


# ============================================================== #
#  HypothesisTester (base)                                       #
# ============================================================== #


class TestHypothesisTester:

    def test_every_leaf_is_registered(self):
        assert HypothesisTester._LEAVES == LEAVES

    def test_leaves_match_the_configs(self):
        assert set(LEAVES) == set(HypothesisTestConfig._LEAVES)

    @pytest.mark.parametrize("method", sorted(LEAVES))
    def test_build_picks_the_leaf(self, cohen, method):
        config = config_for(method, "cohen_kappa")
        tester = HypothesisTester.build(cohen, config)
        assert type(tester) is LEAVES[method]

    @pytest.mark.parametrize("method", sorted(LEAVES))
    def test_result_class_matches(self, cohen, method):
        result = run(cohen, method)
        assert type(result) is LEAVES[method].RESULT_CLASS

    def test_build_refuses_a_non_config(self, cohen):
        with pytest.raises(TypeError, match="hypothesis test config"):
            HypothesisTester.build(cohen, {"tester_method": "uniform_guess"})

    def test_leaf_refuses_a_config_of_another_leaf(self, cohen):
        config = config_for("uniform_guess", "cohen_kappa")
        with pytest.raises(TypeError, match="WithinRaterShuffleTestConfig"):
            WithinRaterShuffleTester(cohen, config)

    def test_config_for_another_coefficient_is_refused(self, cohen):
        config = config_for("uniform_guess", "fleiss_kappa")
        with pytest.raises(ValueError, match="the config is for fleiss_kappa"):
            HypothesisTester.build(cohen, config)

    @pytest.mark.parametrize("cls", [
        HypothesisTester, NormalTheoryTester, WaldTester,
        SimulatedNullTester, PermutationTester, MonteCarloTester,
    ])
    def test_abstract_classes_cannot_be_built(self, cohen, cls):
        config = config_for("uniform_guess", "cohen_kappa")
        with pytest.raises(TypeError):
            cls(cohen, config)

    def test_leaf_with_a_mismatched_result_is_refused(self):
        with pytest.raises(TypeError, match="RESULT_CLASS"):
            class Broken(UniformGuessTester):
                TESTER_METHOD = "uniform_guess"
                RESULT_CLASS = ParametricNullTester.RESULT_CLASS

    def test_undefined_point_is_refused(self):
        codes = np.zeros((6, 2), dtype=INDEX_DTYPE)
        semantics = RatingsSemantics(
            raters=2, categories=UnorderedCategories(("cat0", "cat1"))
        )
        analyzer = CohenKappaAnalyzer(
            clean_ratings(codes, semantics), CohenKappaConfig(n_resamples=10)
        )
        with pytest.raises(ValueError, match="undefined"):
            run(analyzer, "uniform_guess")

    @pytest.mark.parametrize("method", sorted(LEAVES))
    def test_alternative_and_alpha_reach_the_result(self, cohen, method):
        result = run(cohen, method, alternative="two-sided", alpha=0.1)
        assert (result.alternative, result.alpha) == ("two-sided", 0.1)
        assert result.reject_null == (result.p_value < 0.1)


# ============================================================== #
#  H₀ statement: ZERO_FOR against each coefficient's chance model #
# ============================================================== #


ANALYZERS = {
    "fleiss_kappa": (FleissKappaAnalyzer, FleissKappaConfig, "pooled"),
    "scott_pi": (ScottPiAnalyzer, ScottPiConfig, "pooled"),
    "cohen_kappa": (CohenKappaAnalyzer, CohenKappaConfig, "per_rater"),
    "krippendorff_alpha": (
        KrippendorffAlphaAnalyzer, KrippendorffAlphaConfig, "krippendorff"
    ),
    "gwet_ac1": (GwetAC1Analyzer, GwetAC1Config, "gwet"),
    "brennan_prediger": (
        BrennanPredigerAnalyzer, BrennanPredigerConfig, "uniform"
    ),
}
EQUALS_ZERO = {
    "within_rater_shuffle": {"per_rater"},
    "pool_and_redistribute": {"pooled", "krippendorff", "per_rater"},
    "uniform_guess": {"per_rater", "pooled", "krippendorff", "gwet",
                      "uniform"},
    "fixed_probability_guess": {"per_rater", "pooled", "krippendorff"},
    "bootstrap_wald": {"per_rater", "pooled", "krippendorff", "gwet",
                       "uniform"},
}


class TestNullStatement:

    @pytest.mark.parametrize("method", sorted(EQUALS_ZERO))
    @pytest.mark.parametrize("coefficient", sorted(ANALYZERS))
    def test_equals_zero_only_where_the_null_makes_it_zero(
        self, two_rater_ratings, method, coefficient
    ):
        analyzer_cls, config_cls, chance = ANALYZERS[coefficient]
        analyzer = analyzer_cls(
            two_rater_ratings, config_cls(n_resamples=50)
        )
        statement = run(analyzer, method).null_hypothesis
        if chance in EQUALS_ZERO[method]:
            assert statement.endswith("= 0")
        else:
            assert "null mean" in statement
            assert statement.startswith(
                f"H₀: {LEAVES[method]._NULL_WORDS} ("
            )

    def test_weights_named(self):
        categories = OrderedCategories(("cat0", "cat1"), weighting="linear")
        analyzer = CohenKappaAnalyzer(
            random_ratings(n_raters=2, categories=categories),
            CohenKappaConfig(n_resamples=50),
        )
        statement = run(analyzer, "uniform_guess").null_hypothesis
        assert statement == "H₀: Cohen's κ (linear weights) = 0"


# ============================================================== #
#  Normal-theory testers                                         #
# ============================================================== #


class TestParametricNullTester:

    def test_cohen_matches_the_published_variance(self, cohen):
        from interrater.analyzers.variance_functions import (
            cohen_null_variance,
        )

        result = run(cohen, "parametric_null")
        p_a, p_b = cohen._compute_marginals()
        se = np.sqrt(cohen_null_variance(p_a, p_b, 10, None))
        assert result.standard_error == pytest.approx(se)
        assert result.null_mean == 0
        assert result.p_value == pytest.approx(
            stats.norm.sf(result.point_estimate / se)
        )
        assert "Eq. 14" in result.null_variance_reference

    def test_fleiss_null_mean_is_the_bias_correction(self, fleiss):
        result = run(fleiss, "parametric_null")
        assert result.null_mean == pytest.approx(-1 / (10 * 2))
        assert result.z_statistic == pytest.approx(
            (result.point_estimate + 1 / 20) / result.standard_error
        )

    def test_scott(self, two_rater_ratings):
        analyzer = ScottPiAnalyzer(
            two_rater_ratings, ScottPiConfig(n_resamples=50)
        )
        assert run(analyzer, "parametric_null").null_mean == (
            pytest.approx(-1 / 10)
        )

    def test_unbalanced_data_refused(self):
        codes = np.array(
            [[0, 0, 1], [1, 1, EMPTY], [0, 1, 0], [1, 1, 1], [0, 0, 0],
             [1, 0, 1]],
            dtype=INDEX_DTYPE,
        )
        semantics = RatingsSemantics(
            raters=3, categories=UnorderedCategories(("cat0", "cat1"))
        )
        analyzer = FleissKappaAnalyzer(
            clean_ratings(codes, semantics),
            FleissKappaConfig(n_resamples=10, balanced_data_only=False),
        )
        config = config_for("parametric_null", "fleiss_kappa")
        with pytest.raises(ValueError, match="same number of raters"):
            HypothesisTester.build(analyzer, config)

    def test_weights_refused_for_fleiss(self):
        categories = OrderedCategories(("cat0", "cat1"), weighting="linear")
        analyzer = FleissKappaAnalyzer(
            random_ratings(categories=categories),
            FleissKappaConfig(n_resamples=10),
        )
        config = config_for("parametric_null", "fleiss_kappa")
        with pytest.raises(ValueError, match="unweighted null variance"):
            HypothesisTester.build(analyzer, config)

    def test_weights_accepted_for_cohen(self):
        # Three categories: with two, linear weights are the identity
        categories = OrderedCategories(
            ("cat0", "cat1", "cat2"), weighting="linear"
        )
        analyzer = CohenKappaAnalyzer(
            random_ratings(n_raters=2, categories=categories),
            CohenKappaConfig(n_resamples=10),
        )
        result = run(analyzer, "parametric_null")
        assert "Eq. 9" in result.null_variance_reference


class TestBootstrapWaldTester:

    def test_se_is_the_sd_of_the_interval_draws(self, cohen):
        result = run(cohen, "bootstrap_wald")
        draws = cohen._bootstrap_draws
        usable = draws[~np.isnan(draws)]
        assert result.standard_error == pytest.approx(np.std(usable, ddof=1))
        assert result.n_bootstrap_requested == 200
        assert result.n_bootstrap_usable == usable.size
        assert result.bootstrap_random_state == 42

    def test_draws_are_computed_once(self, cohen, monkeypatch):
        calls = []
        original = type(cohen)._bootstrap_distribution

        def counted(self):
            calls.append(1)
            return original(self)

        monkeypatch.setattr(
            type(cohen), "_bootstrap_distribution", counted
        )
        interval_draws = cohen.estimate().confidence_interval
        run(cohen, "bootstrap_wald")
        assert len(calls) == 1
        assert interval_draws is not None

    def test_refused_without_draws(self, two_rater_ratings):
        with pytest.warns(UserWarning, match="parametric_null"):
            config = CohenKappaConfig(ci_method="parametric_null")
        analyzer = CohenKappaAnalyzer(two_rater_ratings, config)
        test_config = config_for("bootstrap_wald", "cohen_kappa")
        with pytest.raises(ValueError, match="makes no draws"):
            HypothesisTester.build(analyzer, test_config)

    def test_every_coefficient(self, two_rater_ratings):
        for analyzer_cls, config_cls, _ in ANALYZERS.values():
            analyzer = analyzer_cls(
                two_rater_ratings, config_cls(n_resamples=100)
            )
            assert run(analyzer, "bootstrap_wald").null_mean == 0


# ============================================================== #
#  Simulated-null testers                                        #
# ============================================================== #


class TestSimulatedNullTester:

    def test_null_is_the_coefficient_on_each_shuffle(self, cohen):
        result = run(cohen, "within_rater_shuffle", n_resamples=40)
        expected = [
            cohen._estimate_from_input(cohen._with_category_index(drawn))
            for drawn in within_rater_shuffle(
                cohen.estimator_input.category_index, n_resamples=40,
                random_state=42,
            )
        ]
        np.testing.assert_array_equal(result.null_distribution, expected)

    def test_counts_and_p(self, cohen):
        result = run(cohen, "within_rater_shuffle", alternative="greater")
        usable = result.null_distribution[
            ~np.isnan(result.null_distribution)
        ]
        above = int(np.sum(usable >= result.point_estimate - 1e-12))
        assert result.n_at_or_above == above
        assert result.p_value == pytest.approx(
            (above + 1) / (usable.size + 1)
        )

    def test_seed_reproduces(self, cohen):
        first = run(cohen, "pool_and_redistribute", random_state=3)
        second = run(cohen, "pool_and_redistribute", random_state=3)
        np.testing.assert_array_equal(
            first.null_distribution, second.null_distribution
        )

    @pytest.mark.parametrize("method,coefficient,analyzer_cls,config_cls", [
        ("within_rater_shuffle", "cohen_kappa", CohenKappaAnalyzer,
         CohenKappaConfig),
        ("pool_and_redistribute", "krippendorff_alpha",
         KrippendorffAlphaAnalyzer, KrippendorffAlphaConfig),
        ("uniform_guess", "gwet_ac1", GwetAC1Analyzer, GwetAC1Config),
        ("fixed_probability_guess", "fleiss_kappa", FleissKappaAnalyzer,
         FleissKappaConfig),
    ])
    def test_null_mean_near_zero_where_zero(
        self, method, coefficient, analyzer_cls, config_cls
    ):
        analyzer = analyzer_cls(
            random_ratings(n_subjects=200, n_raters=2, seed=1),
            config_cls(n_resamples=10),
        )
        result = run(analyzer, method, n_resamples=400)
        assert result.null_hypothesis.endswith("= 0")
        assert abs(np.nanmean(result.null_distribution)) < 0.02


class TestCounts:
    """The counts and p-value every simulated-null test uses."""

    @pytest.fixture
    def tester(self, fleiss):
        config = config_for("within_rater_shuffle", "fleiss_kappa")
        return HypothesisTester.build(fleiss, config)

    def test_nan_draws_skipped_and_counted(self, tester):
        """3 of 5 draws usable, none at or above 0.35: greater = 1/4."""
        null = np.array([0.1, 0.2, np.nan, 0.3, np.nan])
        assert tester._counts(0.35, null) == {
            "n_usable": 3, "n_at_or_above": 0, "n_at_or_below": 3,
        }

    def test_all_nan_draws_refused(self, tester):
        with pytest.raises(ValueError, match="every draw"):
            tester._counts(0.35, np.array([np.nan, np.nan]))

    @pytest.mark.parametrize("alternative, expected", [
        ("greater", 1 / 100), ("two-sided", 2 / 100), ("less", 1.0),
    ])
    def test_observed_beyond_every_draw(self, fleiss, alternative, expected):
        """99 draws, all below the observed value."""
        config = config_for(
            "within_rater_shuffle", "fleiss_kappa", alternative=alternative
        )
        tester = HypothesisTester.build(fleiss, config)
        null = np.linspace(-0.1, 0.1, 99)
        assert tester._p_value(0.5, null) == pytest.approx(expected)

    def test_ties_within_rounding_count(self, tester):
        point = 0.3
        null = np.array([point + 1e-15, point - 1e-15, 0.0])
        counts = tester._counts(point, null)
        assert (counts["n_at_or_above"], counts["n_at_or_below"]) == (2, 3)


class TestFixedProbabilityGuessTester:

    def test_categories_must_match(self, cohen):
        config = config_for(
            "fixed_probability_guess", "cohen_kappa",
            probabilities={"cat0": 0.5, "other": 0.5},
        )
        with pytest.raises(ValueError, match="missing \\['cat1'\\]"):
            HypothesisTester.build(cohen, config)

    def test_probabilities_reach_the_result(self, cohen):
        result = run(cohen, "fixed_probability_guess")
        assert dict(result.probabilities) == PROBABILITIES

    def test_ac1_not_zero_under_skewed_guessing(self):
        analyzer = GwetAC1Analyzer(
            random_ratings(n_subjects=200, n_raters=2, seed=2),
            GwetAC1Config(n_resamples=10),
        )
        result = run(
            analyzer, "fixed_probability_guess", n_resamples=400,
            probabilities={"cat0": 0.1, "cat1": 0.9},
        )
        # 1 - 2 * 0.1 * 0.9 = 0.82 agreement, against AC1's chance 0.18
        assert np.nanmean(result.null_distribution) == pytest.approx(
            0.78, abs=0.05
        )


# ============================================================== #
#  monte_carlo_resampling                                        #
# ============================================================== #


CODES = np.array(
    [[0, 1, EMPTY], [1, EMPTY, 0], [0, 0, 1], [EMPTY, 1, 1]],
    dtype=INDEX_DTYPE,
)


class TestMonteCarloResampling:

    @pytest.mark.parametrize("draws", [
        lambda: uniform_guess(CODES, 3, n_resamples=20),
        lambda: fixed_probability_guess(
            CODES, np.array([0.2, 0.3, 0.5]), n_resamples=20
        ),
    ])
    def test_empty_cells_stay_empty(self, draws):
        for drawn in draws():
            assert drawn.dtype == CODES.dtype
            np.testing.assert_array_equal(drawn == EMPTY, CODES == EMPTY)
            assert drawn[CODES != EMPTY].max() <= 2

    def test_reproducible(self):
        first = list(uniform_guess(CODES, 2, n_resamples=5, random_state=7))
        second = list(uniform_guess(CODES, 2, n_resamples=5, random_state=7))
        for a, b in zip(first, second):
            np.testing.assert_array_equal(a, b)

    def test_fixed_probabilities_are_used(self):
        codes = np.zeros((1000, 2), dtype=INDEX_DTYPE)
        drawn = next(fixed_probability_guess(
            codes, np.array([0.1, 0.9]), n_resamples=1
        ))
        assert np.mean(drawn == 1) == pytest.approx(0.9, abs=0.03)

    @pytest.mark.parametrize("call,error", [
        (lambda: uniform_guess(CODES, 1, n_resamples=1), ValueError),
        (lambda: uniform_guess(CODES, 2, n_resamples=0), ValueError),
        (lambda: uniform_guess(CODES, 2, random_state=-1), ValueError),
        (lambda: uniform_guess(CODES, 2, n_resamples=True), TypeError),
        (lambda: uniform_guess(CODES.tolist(), 2), TypeError),
        (lambda: fixed_probability_guess(CODES, [0.5, 0.6]), ValueError),
        (lambda: fixed_probability_guess(CODES, [0.0, 1.0]), ValueError),
    ])
    def test_refused(self, call, error):
        with pytest.raises(error):
            next(call())
