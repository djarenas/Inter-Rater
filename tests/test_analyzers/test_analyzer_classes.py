"""Tests for analyzer classes -- hierarchy, construction, guards, smoke estimates.

Deterministic tests only where possible. Smoke estimates use n_resamples=10
for speed. No numerical correctness assertions on point estimates -- those
belong in the agreement-function tests. This file exercises the analyzer
layer: config validation, constructor paths, estimate guards, rater
constraints, hypothesis-test guards, and result propagation.
"""

from __future__ import annotations

import dataclasses
import warnings

import numpy as np
import pytest
import yaml

# ------------------------------------------------------------------ #
# Fixtures                                                             #
# ------------------------------------------------------------------ #

from interrater.semantics.categories import UnorderedCategories
from interrater.semantics.ratings_semantics import RatingsSemantics
from interrater.data_objects.ratings import Ratings
from interrater.intermediates.results.ci_results import (
    BootstrapCIResult,
    ParametricCIResult,
)

from fixtures.through_cleaner import clean_ratings


def _assert_bootstrap_interval(
    result, n_resamples: int, method: str = "percentile"
) -> None:
    """
    Assert the interval is a real one, not merely present.

    These smoke tests used to check ``isinstance(ci, tuple)``, which a pair
    of NaNs passed as happily as a working interval. An interval now states
    what it is, so the smoke test states what it expects: the method that
    was asked for, the number of draws it saw, and that bounds exist at all.

    Containment of the point estimate is deliberately not asserted. It is
    not an invariant -- strong bias correction can legitimately break it --
    and with n_resamples=10 it would be flaky besides.
    """
    ci = result.confidence_interval
    assert isinstance(ci, BootstrapCIResult)
    assert ci.method_intended == method
    assert ci.n_resamples == n_resamples
    assert 0 <= ci.n_failed <= n_resamples
    assert ci.is_defined
    assert ci.lower <= ci.upper


def _assert_parametric_interval(result) -> None:
    """The parametric path returns a different kind of interval entirely."""
    ci = result.confidence_interval
    assert isinstance(ci, ParametricCIResult)
    assert not isinstance(ci, BootstrapCIResult)
    assert ci.variance_source == "null"
    assert ci.is_defined
    assert ci.lower <= ci.upper
    assert (ci.method_intended, ci.method_used) == ("parametric_null", "parametric_null")


def _make_ratings(n_raters: int = 3) -> Ratings:
    """Build a minimal balanced Ratings fixture."""
    cats = UnorderedCategories(
        names=("A", "B"), labels={"A": "A", "B": "B"}
    )
    sem = RatingsSemantics(raters=n_raters, categories=cats)
    if n_raters == 2:
        ci = np.array(
            [[0, 1], [1, 0], [0, 0], [1, 1]],
            dtype=np.int8,
        )
    elif n_raters == 3:
        ci = np.array(
            [[0, 1, 0], [1, 0, 1], [0, 1, 1], [1, 1, 0]],
            dtype=np.int8,
        )
    else:
        raise ValueError(f"Fixture does not support n_raters={n_raters}")
    return clean_ratings(category_index=ci, semantics=sem)


# ------------------------------------------------------------------ #
# Module-level _ERROR_PREFIX                                           #
# ------------------------------------------------------------------ #


_ANALYZER_MODULES = [
    ("interrater.analyzers.analyzer", "[Analyzer] Error"),
    ("interrater.analyzers.group_analyzer", "[GroupAnalyzer] Error"),
    (
        "interrater.analyzers.individual_marginal_analyzer",
        "[IndividualMarginalAnalyzer] Error",
    ),
    (
        "interrater.analyzers.fleiss_kappa_analyzer",
        "[FleissKappaAnalyzer] Error",
    ),
    ("interrater.analyzers.gwet_ac1_analyzer", "[GwetAC1Analyzer] Error"),
    (
        "interrater.analyzers.brennan_prediger_analyzer",
        "[BrennanPredigerAnalyzer] Error",
    ),
    (
        "interrater.analyzers.krippendorff_alpha_analyzer",
        "[KrippendorffAlphaAnalyzer] Error",
    ),
    ("interrater.analyzers.scott_pi_analyzer", "[ScottPiAnalyzer] Error"),
    (
        "interrater.analyzers.cohen_kappa_analyzer",
        "[CohenKappaAnalyzer] Error",
    ),
    (
        "interrater.analyzers.conger_kappa_analyzer",
        "[CongerKappaAnalyzer] Error",
    ),
    (
        "interrater.analyzers.light_kappa_analyzer",
        "[LightKappaAnalyzer] Error",
    ),
]


class TestErrorPrefixes:
    """Every analyzer module exposes _ERROR_PREFIX at module level."""

    @pytest.mark.parametrize(
        "module_path, expected_prefix",
        _ANALYZER_MODULES,
        ids=[m.rsplit(".", 1)[-1] for m, _ in _ANALYZER_MODULES],
    )
    def test_error_prefix_at_module_level(self, module_path, expected_prefix):
        import importlib

        mod = importlib.import_module(module_path)
        assert hasattr(mod, "_ERROR_PREFIX")
        assert mod._ERROR_PREFIX == expected_prefix


# ------------------------------------------------------------------ #
# Class hierarchy                                                      #
# ------------------------------------------------------------------ #


class TestClassHierarchy:
    """Verify inheritance chains and which coefficients accept weights."""

    _GROUP = ("group_analyzer", "GroupAnalyzer")
    _INDIVIDUAL = ("individual_marginal_analyzer", "IndividualMarginalAnalyzer")

    @pytest.mark.parametrize("module, name, base, weighted", [
        ("fleiss_kappa_analyzer", "FleissKappaAnalyzer", _GROUP, True),
        ("brennan_prediger_analyzer", "BrennanPredigerAnalyzer", _GROUP, True),
        ("krippendorff_alpha_analyzer", "KrippendorffAlphaAnalyzer", _GROUP, True),
        ("gwet_ac1_analyzer", "GwetAC1Analyzer", _GROUP, True),
        ("scott_pi_analyzer", "ScottPiAnalyzer", _GROUP, False),
        ("cohen_kappa_analyzer", "CohenKappaAnalyzer", _INDIVIDUAL, True),
        ("conger_kappa_analyzer", "CongerKappaAnalyzer", _INDIVIDUAL, False),
        ("light_kappa_analyzer", "LightKappaAnalyzer", _INDIVIDUAL, False),
    ])
    def test_base_and_weights(self, module, name, base, weighted):
        import importlib

        def load(mod, attr):
            return getattr(importlib.import_module(f"interrater.analyzers.{mod}"), attr)

        assert issubclass(load(module, name), load(*base))
        assert load(module, name)._ACCEPTS_WEIGHTS is weighted


# ------------------------------------------------------------------ #
# Config type validation                                               #
# ------------------------------------------------------------------ #


class TestConfigTypeValidation:
    """Each leaf analyzer rejects a config from a different analyzer."""

    def test_fleiss_rejects_gwet_config(self):
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import GwetAC1Config

        with pytest.raises(TypeError, match=r"\[FleissKappaAnalyzer\] Error"):
            FleissKappaAnalyzer(_make_ratings(3), GwetAC1Config())

    def test_gwet_rejects_fleiss_config(self):
        from interrater.analyzers.gwet_ac1_analyzer import GwetAC1Analyzer
        from interrater.analyzers.configs import FleissKappaConfig

        with pytest.raises(TypeError, match=r"\[GwetAC1Analyzer\] Error"):
            GwetAC1Analyzer(_make_ratings(3), FleissKappaConfig())

    def test_brennan_prediger_rejects_fleiss_config(self):
        from interrater.analyzers.brennan_prediger_analyzer import (
            BrennanPredigerAnalyzer,
        )
        from interrater.analyzers.configs import FleissKappaConfig

        with pytest.raises(
            TypeError, match=r"\[BrennanPredigerAnalyzer\] Error"
        ):
            BrennanPredigerAnalyzer(_make_ratings(3), FleissKappaConfig())

    def test_krippendorff_rejects_fleiss_config(self):
        from interrater.analyzers.krippendorff_alpha_analyzer import (
            KrippendorffAlphaAnalyzer,
        )
        from interrater.analyzers.configs import FleissKappaConfig

        with pytest.raises(
            TypeError, match=r"\[KrippendorffAlphaAnalyzer\] Error"
        ):
            KrippendorffAlphaAnalyzer(_make_ratings(3), FleissKappaConfig())

    def test_scott_rejects_gwet_config(self):
        from interrater.analyzers.scott_pi_analyzer import ScottPiAnalyzer
        from interrater.analyzers.configs import GwetAC1Config

        with pytest.raises(TypeError, match=r"\[ScottPiAnalyzer\] Error"):
            ScottPiAnalyzer(_make_ratings(2), GwetAC1Config())

    def test_cohen_rejects_conger_config(self):
        from interrater.analyzers.cohen_kappa_analyzer import CohenKappaAnalyzer
        from interrater.analyzers.configs import CongerKappaConfig

        with pytest.raises(TypeError, match=r"\[CohenKappaAnalyzer\] Error"):
            CohenKappaAnalyzer(_make_ratings(2), CongerKappaConfig())

    def test_conger_rejects_cohen_config(self):
        from interrater.analyzers.conger_kappa_analyzer import CongerKappaAnalyzer
        from interrater.analyzers.configs import CohenKappaConfig

        with pytest.raises(TypeError, match=r"\[CongerKappaAnalyzer\] Error"):
            CongerKappaAnalyzer(_make_ratings(3), CohenKappaConfig())

    def test_light_rejects_cohen_config(self):
        from interrater.analyzers.light_kappa_analyzer import LightKappaAnalyzer
        from interrater.analyzers.configs import CohenKappaConfig

        with pytest.raises(TypeError, match=r"\[LightKappaAnalyzer\] Error"):
            LightKappaAnalyzer(_make_ratings(3), CohenKappaConfig())


# ------------------------------------------------------------------ #
# Constructors -- Ratings only                                         #
# ------------------------------------------------------------------ #


class TestNoCountsConstructor:
    """Every analyzer is built from Ratings; none has a counts constructor."""

    def test_no_analyzer_builds_from_counts(self):
        from interrater import (
            BrennanPredigerAnalyzer, CohenKappaAnalyzer, CongerKappaAnalyzer,
            FleissKappaAnalyzer, GwetAC1Analyzer, KrippendorffAlphaAnalyzer,
            LightKappaAnalyzer, ScottPiAnalyzer,
        )

        for cls in (
            BrennanPredigerAnalyzer, CohenKappaAnalyzer, CongerKappaAnalyzer,
            FleissKappaAnalyzer, GwetAC1Analyzer, KrippendorffAlphaAnalyzer,
            LightKappaAnalyzer, ScottPiAnalyzer,
        ):
            assert not hasattr(cls, "build_from_nij_matrix"), cls.__name__
            assert not hasattr(cls, "estimate_from_nij_matrix"), cls.__name__


# ------------------------------------------------------------------ #
# Rater constraints                                                    #
# ------------------------------------------------------------------ #


class TestRaterConstraints:
    """Cohen and Scott require exactly 2 raters."""

    def test_cohen_rejects_three_raters(self):
        from interrater.analyzers.cohen_kappa_analyzer import CohenKappaAnalyzer
        from interrater.analyzers.configs import CohenKappaConfig

        with pytest.raises(ValueError):
            CohenKappaAnalyzer(_make_ratings(3), CohenKappaConfig())

    def test_cohen_accepts_two_raters(self):
        from interrater.analyzers.cohen_kappa_analyzer import CohenKappaAnalyzer
        from interrater.analyzers.configs import CohenKappaConfig

        a = CohenKappaAnalyzer(_make_ratings(2), CohenKappaConfig())
        assert a.ratings is not None

    def test_scott_rejects_three_raters_from_ratings(self):
        from interrater.analyzers.scott_pi_analyzer import ScottPiAnalyzer
        from interrater.analyzers.configs import ScottPiConfig

        with pytest.raises(ValueError):
            ScottPiAnalyzer(_make_ratings(3), ScottPiConfig())

    def test_scott_accepts_two_raters_from_ratings(self):
        from interrater.analyzers.scott_pi_analyzer import ScottPiAnalyzer
        from interrater.analyzers.configs import ScottPiConfig

        a = ScottPiAnalyzer(_make_ratings(2), ScottPiConfig())
        assert a.ratings is not None

# ------------------------------------------------------------------ #
# Hypothesis test guards                                               #
# ------------------------------------------------------------------ #


class TestHypothesisTestGuards:
    """Hypothesis test guards: no config, wrong method, no ratings."""

    def test_fleiss_no_ht_config_raises(self):
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        a = FleissKappaAnalyzer(_make_ratings(3), FleissKappaConfig())
        with pytest.raises(ValueError, match="hypothesis_test_config"):
            a.hypothesis_test()

    def test_gwet_no_ht_config_raises(self):
        from interrater.analyzers.gwet_ac1_analyzer import GwetAC1Analyzer
        from interrater.analyzers.configs import GwetAC1Config

        a = GwetAC1Analyzer(_make_ratings(3), GwetAC1Config())
        with pytest.raises(ValueError, match="hypothesis_test_config"):
            a.hypothesis_test()

    def test_gwet_rejects_parametric_null_at_config_level(self):
        """AC1 rejects parametric_null in config __post_init__."""
        from interrater.analyzers.configs import GwetAC1Config
        from interrater.analyzers.configs.hypothesis_test_config import (
            HypothesisTestConfig,
        )

        with pytest.raises(ValueError, match="parametric_null"):
            GwetAC1Config(
                hypothesis_test_config=HypothesisTestConfig(
                    method="parametric_null"
                )
            )

    def test_light_rejects_parametric_null_at_config_level(self):
        """Light rejects parametric_null in config __post_init__."""
        from interrater.analyzers.configs import LightKappaConfig
        from interrater.analyzers.configs.hypothesis_test_config import (
            HypothesisTestConfig,
        )

        with pytest.raises(ValueError, match="parametric_null"):
            LightKappaConfig(
                hypothesis_test_config=HypothesisTestConfig(
                    method="parametric_null"
                )
            )

    def test_bp_rejects_parametric_null_at_config_level(self):
        """BP rejects parametric_null in config __post_init__."""
        from interrater.analyzers.configs import BrennanPredigerConfig
        from interrater.analyzers.configs.hypothesis_test_config import (
            HypothesisTestConfig,
        )

        with pytest.raises(ValueError, match="parametric_null"):
            BrennanPredigerConfig(
                hypothesis_test_config=HypothesisTestConfig(
                    method="parametric_null"
                )
            )

    def test_krippendorff_rejects_parametric_null_at_config_level(self):
        """Krippendorff rejects parametric_null in config __post_init__."""
        from interrater.analyzers.configs import KrippendorffAlphaConfig
        from interrater.analyzers.configs.hypothesis_test_config import (
            HypothesisTestConfig,
        )

        with pytest.raises(ValueError, match="parametric_null"):
            KrippendorffAlphaConfig(
                hypothesis_test_config=HypothesisTestConfig(
                    method="parametric_null"
                )
            )

    def test_conger_rejects_parametric_null_at_config_level(self):
        """Conger rejects parametric_null in config __post_init__."""
        from interrater.analyzers.configs import CongerKappaConfig
        from interrater.analyzers.configs.hypothesis_test_config import (
            HypothesisTestConfig,
        )

        with pytest.raises(ValueError, match="parametric_null"):
            CongerKappaConfig(
                hypothesis_test_config=HypothesisTestConfig(
                    method="parametric_null"
                )
            )

# ------------------------------------------------------------------ #
# Hypothesis test through the analyzer                                 #
# ------------------------------------------------------------------ #


def _ht_analyzer(name: str, request):
    """An analyzer for one hypothesis-test case, on its usual fixture data."""
    from interrater.analyzers import (
        CohenKappaAnalyzer, FleissKappaAnalyzer, ScottPiAnalyzer,
    )
    from interrater.analyzers.configs import (
        CohenKappaConfig, FleissKappaConfig, ScottPiConfig,
    )
    from interrater.analyzers.configs.hypothesis_test_config import (
        HypothesisTestConfig,
    )

    parametric = HypothesisTestConfig(method="parametric_null")
    permutation = HypothesisTestConfig(method="permutation", n_resamples=200)
    cases = {
        "fleiss_parametric":    (FleissKappaAnalyzer, FleissKappaConfig, parametric, "fleiss_1971_ratings"),
        "scott_parametric":     (ScottPiAnalyzer, ScottPiConfig, parametric, "two_rater_ratings"),
        "cohen_parametric":     (CohenKappaAnalyzer, CohenKappaConfig, parametric, "two_rater_ratings"),
        "fleiss_permutation":   (FleissKappaAnalyzer, FleissKappaConfig, permutation, "fleiss_1971_ratings"),
    }
    analyzer_cls, config_cls, ht, data = cases[name]
    config = config_cls(hypothesis_test_config=ht)
    return analyzer_cls(request.getfixturevalue(data), config)


_HT_CASES = ["fleiss_parametric", "scott_parametric", "cohen_parametric", "fleiss_permutation"]


class TestHypothesisTestThroughAnalyzer:
    """
    hypothesis_test() end to end: the decision is a plain Python bool that
    agrees with p and alpha, and Fleiss (1971) rejects H₀.
    """

    @pytest.mark.parametrize("name", _HT_CASES)
    def test_reject_null_is_a_plain_bool(self, name, request):
        """Not numpy.bool_: a plain bool survives JSON, YAML and `is True`."""
        result = _ht_analyzer(name, request).hypothesis_test()
        assert type(result.reject_null) is bool

    @pytest.mark.parametrize("name", _HT_CASES)
    def test_reject_null_agrees_with_p_and_alpha(self, name, request):
        result = _ht_analyzer(name, request).hypothesis_test()
        if result.p_value < result.alpha:
            assert result.reject_null is True
        elif result.p_value > result.alpha:
            assert result.reject_null is False

    def test_fleiss_1971_rejects_the_null(self, request):
        """Fleiss (1971): kappa 0.430 on 30 subjects is far from chance."""
        result = _ht_analyzer("fleiss_parametric", request).hypothesis_test()
        assert result.reject_null is True

# ------------------------------------------------------------------ #
# Hypothesis test on an undefined coefficient                          #
# ------------------------------------------------------------------ #


def _all_same_ratings(n_raters: int) -> Ratings:
    """Every rater gives every subject the same answer."""
    cats = UnorderedCategories(names=("A", "B"), labels={"A": "A", "B": "B"})
    sem = RatingsSemantics(raters=n_raters, categories=cats)
    ci = np.zeros((6, n_raters), dtype=np.int8)
    return clean_ratings(category_index=ci, semantics=sem)


class TestHypothesisTestUndefinedCoefficient:
    """
    When every rating is the same, six coefficients are undefined (NaN).
    Their permutation test used to report p = 0 and reject; it must refuse.
    Gwet's AC1 and Brennan-Prediger are defined there (1.0) and still run.
    """

    @pytest.mark.parametrize("name, n_raters", [
        ("FleissKappa", 3), ("ScottPi", 2), ("KrippendorffAlpha", 3),
        ("CohenKappa", 2), ("CongerKappa", 3), ("LightKappa", 3),
    ])
    # Light averages its pair values; all NaN here, so numpy says so.
    @pytest.mark.filterwarnings("ignore:Mean of empty slice:RuntimeWarning")
    def test_undefined_refused(self, name, n_raters):
        import interrater.analyzers as A
        import interrater.analyzers.configs as C
        from interrater.analyzers.configs import HypothesisTestConfig

        ht = HypothesisTestConfig(method="permutation", n_resamples=20)
        config = getattr(C, f"{name}Config")(hypothesis_test_config=ht)
        a = getattr(A, f"{name}Analyzer")(_all_same_ratings(n_raters), config)
        with pytest.raises(ValueError, match="undefined"):
            a.hypothesis_test()

    @pytest.mark.parametrize("name", ["GwetAC1", "BrennanPrediger"])
    def test_defined_still_runs(self, name):
        import interrater.analyzers as A
        import interrater.analyzers.configs as C
        from interrater.analyzers.configs import HypothesisTestConfig

        ht = HypothesisTestConfig(method="permutation", n_resamples=20)
        config = getattr(C, f"{name}Config")(hypothesis_test_config=ht)
        result = getattr(A, f"{name}Analyzer")(_all_same_ratings(3), config).hypothesis_test()
        assert result.point_estimate == 1.0
        assert not result.reject_null


# ------------------------------------------------------------------ #
# parametric_null only where its formula applies                       #
# ------------------------------------------------------------------ #


def _three_cat_ratings(n_raters: int, ordered: bool = False, unbalanced: bool = False) -> Ratings:
    """40 subjects, 3 categories; raters copy a true answer 70% of the time."""
    from interrater.semantics.categories import OrderedCategories

    rng = np.random.default_rng(42)
    truth = rng.integers(0, 3, 40)
    codes = np.where(
        rng.random((40, n_raters)) < 0.7, truth[:, None], rng.integers(0, 3, (40, n_raters)),
    ).astype(np.int8)
    if unbalanced:
        codes[:5, -1] = -1  # five subjects lose their last rater
    names, labels = ("A", "B", "C"), {"A": "A", "B": "B", "C": "C"}
    cats = (OrderedCategories(names=names, labels=labels, weighting="linear") if ordered
            else UnorderedCategories(names=names, labels=labels))
    return clean_ratings(category_index=codes, semantics=RatingsSemantics(raters=n_raters, categories=cats))


# The coefficients that take weights, with the panel size each one is run on
_WEIGHTED = [
    ("FleissKappa", 3), ("GwetAC1", 3), ("BrennanPrediger", 3),
    ("KrippendorffAlpha", 3), ("CohenKappa", 2),
]

# A declared matrix that no weighting scheme gives
_DECLARED = [[1.0, 0.8, 0.0], [0.8, 1.0, 0.5], [0.0, 0.5, 1.0]]


def _with_categories(n_raters: int, categories) -> Ratings:
    """The same codes as _three_cat_ratings, under other categories."""
    codes = _three_cat_ratings(n_raters).category_index
    return clean_ratings(category_index=codes.copy(),
                   semantics=RatingsSemantics(raters=n_raters, categories=categories))


def _weighted_result(name: str, n_raters: int, categories):
    analyzer_cls, config_cls = _analyzer_and_config(name)
    ratings = _with_categories(n_raters, categories)
    return analyzer_cls(ratings, config_cls(n_resamples=20, random_state=42)).estimate()


class TestResultsRecordWeightMatrix:
    """
    A weighted result records the matrix it used, so a report shows the
    numbers and not only the name of the scheme: None when unweighted, the
    scheme's matrix for ordered categories, the declared one for weighted.
    """

    @pytest.mark.parametrize("name, n_raters", _WEIGHTED)
    def test_unordered_records_none(self, name, n_raters):
        result = _weighted_result(name, n_raters, UnorderedCategories(("A", "B", "C")))
        assert result.weights_type == "identity"
        assert result.summary()["weight_matrix"] is None

    @pytest.mark.parametrize("name, n_raters", _WEIGHTED)
    @pytest.mark.parametrize("weighting", ["linear", "quadratic"])
    def test_ordered_records_the_scheme_matrix(self, name, n_raters, weighting):
        from interrater.semantics.categories import OrderedCategories

        categories = OrderedCategories(("A", "B", "C"), weighting=weighting)
        result = _weighted_result(name, n_raters, categories)
        assert result.weights_type == weighting
        assert result.summary()["weight_matrix"] == categories.weight_matrix().tolist()

    @pytest.mark.parametrize("name, n_raters", _WEIGHTED)
    def test_weighted_records_the_declared_matrix(self, name, n_raters):
        from interrater.semantics.categories import WeightedCategories

        categories = WeightedCategories(("A", "B", "C"), np.array(_DECLARED))
        result = _weighted_result(name, n_raters, categories)
        assert result.weights_type == "custom"
        assert result.summary()["weight_matrix"] == _DECLARED

    @pytest.mark.parametrize("name, n_raters", _WEIGHTED)
    def test_matrix_on_an_unweighted_result_refused(self, name, n_raters):
        result = _weighted_result(name, n_raters, UnorderedCategories(("A", "B", "C")))
        identity = np.eye(3).tolist()
        with pytest.raises(ValueError, match="weight_matrix must be None exactly when weights_type is 'identity'"):
            dataclasses.replace(result, weight_matrix=identity)

    @pytest.mark.parametrize("name, n_raters", _WEIGHTED)
    def test_non_square_matrix_refused(self, name, n_raters):
        from interrater.semantics.categories import OrderedCategories

        result = _weighted_result(name, n_raters, OrderedCategories(("A", "B", "C"), weighting="linear"))
        with pytest.raises(ValueError, match="weight_matrix must be square, got shape \\(3, 2\\)"):
            dataclasses.replace(result, weight_matrix=[[1.0, 0.5], [0.5, 1.0], [0.0, 0.5]])

    @pytest.mark.parametrize("name, n_raters", _WEIGHTED)
    def test_summary_survives_yaml(self, name, n_raters):
        """Plain types all the way down, so a report can be written as YAML."""
        from interrater.semantics.categories import WeightedCategories

        categories = WeightedCategories(("A", "B", "C"), np.array(_DECLARED))
        summary = _weighted_result(name, n_raters, categories).summary()
        loaded = yaml.safe_load(yaml.safe_dump(summary))
        assert loaded["weight_matrix"] == _DECLARED
        assert loaded["weights_type"] == "custom"


class TestAnalyzersReadWeightsFromSemantics:
    """
    The analyzer takes its weights from the ratings' semantics. A coefficient
    with no weighted form refuses ordered or weighted categories rather than
    quietly computing the unweighted number under a weighted declaration.
    """

    @pytest.mark.parametrize("name, n_raters", [
        ("ScottPiAnalyzer", 2), ("CongerKappa", 3), ("LightKappa", 3),
    ])
    @pytest.mark.parametrize("kind", ["ordered", "weighted"])
    def test_no_weighted_form_refuses_distance_categories(self, name, n_raters, kind):
        from interrater.semantics.categories import OrderedCategories, WeightedCategories

        categories = (
            OrderedCategories(("A", "B", "C"), weighting="quadratic") if kind == "ordered"
            else WeightedCategories(("A", "B", "C"), np.array(_DECLARED))
        )
        analyzer_cls, config_cls = _analyzer_and_config(name)
        with pytest.raises(ValueError) as info:
            analyzer_cls(_with_categories(n_raters, categories), config_cls(n_resamples=20))
        message = str(info.value)
        # One clean prefix: the leaf's own, said once
        assert message.startswith(f"[{analyzer_cls.__name__}] Error: this coefficient has no weighted form")
        assert message.count("Error") == 1
        assert f"kind {kind!r}" in message

    @pytest.mark.parametrize("name, n_raters", _WEIGHTED)
    def test_unordered_means_no_weights(self, name, n_raters):
        analyzer_cls, config_cls = _analyzer_and_config(name)
        analyzer = analyzer_cls(_three_cat_ratings(n_raters), config_cls(n_resamples=20))
        assert analyzer.weights is None

    @pytest.mark.parametrize("name, n_raters", _WEIGHTED)
    def test_ordered_gives_the_declared_scheme(self, name, n_raters):
        from interrater.semantics.categories import OrderedCategories

        categories = OrderedCategories(("A", "B", "C"), weighting="quadratic")
        analyzer_cls, config_cls = _analyzer_and_config(name)
        analyzer = analyzer_cls(_with_categories(n_raters, categories), config_cls(n_resamples=20))
        assert analyzer.weights.kind == "quadratic"
        np.testing.assert_array_equal(analyzer.weights.matrix, categories.weight_matrix())

@pytest.mark.filterwarnings("ignore::UserWarning")  # parametric_null warns; not the subject
class TestParametricNullNeedsItsAssumptions:
    """
    The null variances behind parametric_null assume every subject has the
    same number of raters, and Fleiss' (Eq. 12) has no weighted form. Both
    the interval and the hypothesis test are refused at construction when
    the data break that; Cohen's weighted null variance is published, so
    weighted Cohen still runs.
    """

    @staticmethod
    def _configs(config_cls, **kw):
        from interrater.analyzers.configs import HypothesisTestConfig

        return [
            config_cls(ci_method="parametric_null", **kw),
            config_cls(hypothesis_test_config=HypothesisTestConfig(method="parametric_null"), **kw),
        ]

    @pytest.mark.parametrize("which", [0, 1], ids=["interval", "test"])
    def test_fleiss_unbalanced_refused(self, which):
        from interrater.analyzers import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        config = self._configs(FleissKappaConfig, balanced_data_only=False)[which]
        with pytest.raises(ValueError, match="same number of raters; these data have 2 to 3"):
            FleissKappaAnalyzer(_three_cat_ratings(3, unbalanced=True), config)

    @pytest.mark.parametrize("which", [0, 1], ids=["interval", "test"])
    def test_fleiss_weighted_refused(self, which):
        from interrater.analyzers import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        with pytest.raises(ValueError, match="unweighted null variance"):
            FleissKappaAnalyzer(_three_cat_ratings(3, ordered=True), self._configs(FleissKappaConfig)[which])

    @pytest.mark.parametrize("which", [0, 1], ids=["interval", "test"])
    def test_balanced_unweighted_fleiss_still_runs(self, which):
        from interrater.analyzers import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        FleissKappaAnalyzer(_three_cat_ratings(3), self._configs(FleissKappaConfig)[which])

    @pytest.mark.parametrize("which", [0, 1], ids=["interval", "test"])
    def test_weighted_cohen_still_runs(self, which):
        from interrater.analyzers import CohenKappaAnalyzer
        from interrater.analyzers.configs import CohenKappaConfig

        analyzer = CohenKappaAnalyzer(_three_cat_ratings(2, ordered=True), self._configs(CohenKappaConfig)[which])
        result = analyzer.estimate() if which == 0 else analyzer.hypothesis_test()
        assert np.isfinite(result.point_estimate)

    def test_other_methods_on_unbalanced_data_unaffected(self):
        from interrater.analyzers import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        FleissKappaAnalyzer(
            _three_cat_ratings(3, unbalanced=True),
            FleissKappaConfig(balanced_data_only=False, n_resamples=20),
        ).estimate()


# ------------------------------------------------------------------ #
# p-values: the shared helpers and what every coefficient reports      #
# ------------------------------------------------------------------ #


def _fleiss_analyzer():
    from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
    from interrater.analyzers.configs import FleissKappaConfig

    return FleissKappaAnalyzer(_make_ratings(3), FleissKappaConfig())


class TestPValueHelpers:
    """The two helpers every analyzer now calls."""

    def test_nan_draws_skipped_and_counted(self):
        """3 of 5 draws usable, none at or above 0.35: greater = 1/4."""
        null = np.array([0.1, 0.2, np.nan, 0.3, np.nan])
        d = _fleiss_analyzer()._permutation_p_value(null, 0.35, "two-sided")
        assert (d["n_usable"], d["n_at_or_above"], d["n_at_or_below"]) == (3, 0, 3)
        assert d["p_value"] == pytest.approx(2 * 1 / 4)

    def test_all_nan_draws_refused(self):
        null = np.array([np.nan, np.nan])
        with pytest.raises(ValueError, match="every permutation"):
            _fleiss_analyzer()._permutation_p_value(null, 0.35, "two-sided")

    @pytest.mark.parametrize("alternative, expected", [
        ("greater", 1 / 100), ("two-sided", 2 / 100), ("less", 1.0),
    ])
    def test_observed_beyond_every_draw(self, alternative, expected):
        """99 draws, all below the observed value."""
        null = np.linspace(-0.1, 0.1, 99)
        d = _fleiss_analyzer()._permutation_p_value(null, 0.5, alternative)
        assert d["p_value"] == pytest.approx(expected)

    @pytest.mark.parametrize("alternative, expected", [
        ("two-sided", 0.0455), ("greater", 0.0228), ("less", 0.9772),
    ])
    def test_parametric_z_of_two(self, alternative, expected):
        from interrater.analyzers.analyzer import Analyzer

        assert Analyzer._parametric_p_value(2.0, alternative) == pytest.approx(expected, abs=1e-4)


class TestPValueAgreesAcrossCoefficients:
    """
    With each rater's answer mix held fixed and no missing cells, Fleiss,
    Gwet, Brennan-Prediger, Krippendorff and Conger are all increasing
    rescalings of raw agreement, so the same shuffles rank them the same
    way and their p-values must match. Before 2.1.0 they did not: on this
    data Fleiss gave p = 0.02, Conger 0.055, and Gwet, Brennan-Prediger and
    Krippendorff (then one-sided) about 0.99. All five now give 0.0398.
    """

    @staticmethod
    def _p(name: str) -> float:
        import interrater.analyzers as A
        import interrater.analyzers.configs as C
        from interrater.analyzers.configs import HypothesisTestConfig

        cats = UnorderedCategories(
            names=("A", "B", "C"), labels={"A": "A", "B": "B", "C": "C"}
        )
        rng = np.random.default_rng(42)
        ratings = clean_ratings(
            category_index=rng.integers(0, 3, (30, 3)).astype(np.int8),
            semantics=RatingsSemantics(raters=3, categories=cats),
        )
        ht = HypothesisTestConfig(n_resamples=200, alternative="two-sided")
        config = getattr(C, f"{name}Config")(hypothesis_test_config=ht)
        result = getattr(A, f"{name}Analyzer")(ratings, config).hypothesis_test()
        assert result.alternative == "two-sided"
        return result.p_value

    @pytest.mark.parametrize("name, key", [
        ("FleissKappa", "fleiss_kappa"), ("GwetAC1", "gwet_ac1"),
        ("BrennanPrediger", "brennan_prediger"),
        ("KrippendorffAlpha", "krippendorff_alpha"),
        ("CongerKappa", "conger_kappa"), ("LightKappa", "light_kappa"),
    ])
    def test_result_names_its_coefficient(self, name, key):
        import interrater.analyzers as A
        import interrater.analyzers.configs as C
        from interrater.analyzers.configs import HypothesisTestConfig

        ht = HypothesisTestConfig(n_resamples=20)
        config = getattr(C, f"{name}Config")(hypothesis_test_config=ht)
        result = getattr(A, f"{name}Analyzer")(_make_ratings(3), config).hypothesis_test()
        assert result.coefficient_name == key

    @pytest.mark.parametrize("name, key", [
        ("ScottPi", "scott_pi"), ("CohenKappa", "cohen_kappa"),
    ])
    @pytest.mark.parametrize("method", ["permutation", "parametric_null"])
    def test_two_rater_result_names_its_coefficient(self, name, key, method):
        import interrater.analyzers as A
        import interrater.analyzers.configs as C
        from interrater.analyzers.configs import HypothesisTestConfig

        ht = HypothesisTestConfig(method=method, n_resamples=20)
        config = getattr(C, f"{name}Config")(hypothesis_test_config=ht)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")  # parametric_null warns; not the subject
            result = getattr(A, f"{name}Analyzer")(_make_ratings(2), config).hypothesis_test()
        assert result.coefficient_name == key

    def test_same_two_sided_p(self):
        names = ["FleissKappa", "GwetAC1", "BrennanPrediger",
                 "KrippendorffAlpha", "CongerKappa"]
        p = {name: self._p(name) for name in names}
        assert len(set(p.values())) == 1, p


# ------------------------------------------------------------------ #
# Smoke estimates -- all 8 leaf analyzers                              #
# ------------------------------------------------------------------ #


class TestSmokeEstimates:
    """Run estimate() with n_resamples=10 and verify result structure."""

    def test_fleiss_estimate_from_ratings(self):
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        config = FleissKappaConfig(n_resamples=10, random_state=42)
        a = FleissKappaAnalyzer(_make_ratings(3), config)
        result = a.estimate()

        assert isinstance(result.point_estimate, float)
        _assert_bootstrap_interval(result, n_resamples=10)
        assert result.confidence_interval.draws is not None
        assert len(result.confidence_interval.draws) == 10

    def test_gwet_estimate_from_ratings(self):
        from interrater.analyzers.gwet_ac1_analyzer import GwetAC1Analyzer
        from interrater.analyzers.configs import GwetAC1Config

        config = GwetAC1Config(n_resamples=10, random_state=42)
        a = GwetAC1Analyzer(_make_ratings(3), config)
        result = a.estimate()

        assert isinstance(result.point_estimate, float)
        _assert_bootstrap_interval(result, n_resamples=10)
        assert result.confidence_interval.draws is not None
        assert len(result.confidence_interval.draws) == 10

    def test_brennan_prediger_estimate_from_ratings(self):
        from interrater.analyzers.brennan_prediger_analyzer import (
            BrennanPredigerAnalyzer,
        )
        from interrater.analyzers.configs import BrennanPredigerConfig

        config = BrennanPredigerConfig(n_resamples=10, random_state=42)
        a = BrennanPredigerAnalyzer(_make_ratings(3), config)
        result = a.estimate()

        assert isinstance(result.point_estimate, float)
        _assert_bootstrap_interval(result, n_resamples=10)
        assert result.confidence_interval.draws is not None

    def test_krippendorff_estimate_from_ratings(self):
        from interrater.analyzers.krippendorff_alpha_analyzer import (
            KrippendorffAlphaAnalyzer,
        )
        from interrater.analyzers.configs import KrippendorffAlphaConfig

        config = KrippendorffAlphaConfig(n_resamples=10, random_state=42)
        a = KrippendorffAlphaAnalyzer(_make_ratings(3), config)
        result = a.estimate()

        assert isinstance(result.point_estimate, float)
        _assert_bootstrap_interval(result, n_resamples=10)
        assert result.confidence_interval.draws is not None

    def test_scott_estimate_from_ratings(self):
        from interrater.analyzers.scott_pi_analyzer import ScottPiAnalyzer
        from interrater.analyzers.configs import ScottPiConfig

        config = ScottPiConfig(n_resamples=10, random_state=42)
        a = ScottPiAnalyzer(_make_ratings(2), config)
        result = a.estimate()

        assert isinstance(result.point_estimate, float)
        _assert_bootstrap_interval(result, n_resamples=10)
        assert result.confidence_interval.draws is not None

    def test_cohen_estimate(self):
        from interrater.analyzers.cohen_kappa_analyzer import CohenKappaAnalyzer
        from interrater.analyzers.configs import CohenKappaConfig

        config = CohenKappaConfig(n_resamples=10, random_state=42)
        a = CohenKappaAnalyzer(_make_ratings(2), config)
        result = a.estimate()

        assert isinstance(result.point_estimate, float)
        _assert_bootstrap_interval(result, n_resamples=10)
        assert result.confidence_interval.draws is not None
        assert len(result.confidence_interval.draws) == 10

    def test_conger_estimate(self):
        from interrater.analyzers.conger_kappa_analyzer import CongerKappaAnalyzer
        from interrater.analyzers.configs import CongerKappaConfig

        config = CongerKappaConfig(n_resamples=10, random_state=42)
        a = CongerKappaAnalyzer(_make_ratings(3), config)
        result = a.estimate()

        assert isinstance(result.point_estimate, float)
        _assert_bootstrap_interval(result, n_resamples=10)
        assert result.confidence_interval.draws is not None

    def test_light_estimate(self):
        from interrater.analyzers.light_kappa_analyzer import LightKappaAnalyzer
        from interrater.analyzers.configs import LightKappaConfig

        config = LightKappaConfig(n_resamples=10, random_state=42)
        a = LightKappaAnalyzer(_make_ratings(3), config)
        result = a.estimate()

        assert isinstance(result.point_estimate, float)
        _assert_bootstrap_interval(result, n_resamples=10)
        assert result.confidence_interval.draws is not None
        assert hasattr(result, "n_pairs")

    def test_cohen_parametric_null_ci(self):
        """Cohen supports ci_method='parametric_null' -- no bootstrap."""
        from interrater.analyzers.cohen_kappa_analyzer import CohenKappaAnalyzer
        from interrater.analyzers.configs import CohenKappaConfig

        # Two warnings now travel with this path -- the config names the
        # parameter, the interval names how far off its width is. Both are
        # asserted properly in TestParametricNullDisclosure below.
        with pytest.warns(UserWarning):
            config = CohenKappaConfig(ci_method="parametric_null", random_state=42)
            a = CohenKappaAnalyzer(_make_ratings(2), config)
            result = a.estimate()

        assert isinstance(result.point_estimate, float)
        _assert_parametric_interval(result)
        assert not isinstance(result.confidence_interval, BootstrapCIResult)

    def test_fleiss_parametric_null_ci(self):
        """Fleiss supports ci_method='parametric_null' -- no bootstrap."""
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        # Two warnings now travel with this path -- the config names the
        # parameter, the interval names how far off its width is. Both are
        # asserted properly in TestParametricNullDisclosure below.
        with pytest.warns(UserWarning):
            config = FleissKappaConfig(ci_method="parametric_null", random_state=42)
            a = FleissKappaAnalyzer(_make_ratings(3), config)
            result = a.estimate()

        assert isinstance(result.point_estimate, float)
        _assert_parametric_interval(result)
        assert not isinstance(result.confidence_interval, BootstrapCIResult)

    def test_scott_parametric_null_ci(self):
        """Scott supports ci_method='parametric_null' -- no bootstrap."""
        from interrater.analyzers.scott_pi_analyzer import ScottPiAnalyzer
        from interrater.analyzers.configs import ScottPiConfig

        # Two warnings now travel with this path -- the config names the
        # parameter, the interval names how far off its width is. Both are
        # asserted properly in TestParametricNullDisclosure below.
        with pytest.warns(UserWarning):
            config = ScottPiConfig(ci_method="parametric_null", random_state=42)
            a = ScottPiAnalyzer(_make_ratings(2), config)
            result = a.estimate()

        assert isinstance(result.point_estimate, float)
        _assert_parametric_interval(result)
        assert not isinstance(result.confidence_interval, BootstrapCIResult)


# ------------------------------------------------------------------ #
# Balance profile propagation                                         #
# ------------------------------------------------------------------ #


class TestBalanceProfilePropagation:
    """Result carries the same balance_profile as the analyzer."""

    def test_fleiss_balance_profile_in_result(self):
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        config = FleissKappaConfig(n_resamples=10, random_state=42)
        a = FleissKappaAnalyzer(_make_ratings(3), config)
        result = a.estimate()

        assert result.balance_profile is a.balance_profile

    def test_cohen_balance_profile_in_result(self):
        from interrater.analyzers.cohen_kappa_analyzer import CohenKappaAnalyzer
        from interrater.analyzers.configs import CohenKappaConfig

        config = CohenKappaConfig(n_resamples=10, random_state=42)
        a = CohenKappaAnalyzer(_make_ratings(2), config)
        result = a.estimate()

        assert result.balance_profile is a.balance_profile

    def test_gwet_balance_profile_in_result(self):
        from interrater.analyzers.gwet_ac1_analyzer import GwetAC1Analyzer
        from interrater.analyzers.configs import GwetAC1Config

        config = GwetAC1Config(n_resamples=10, random_state=42)
        a = GwetAC1Analyzer(_make_ratings(3), config)
        result = a.estimate()

        assert result.balance_profile is a.balance_profile

    def test_conger_balance_profile_in_result(self):
        from interrater.analyzers.conger_kappa_analyzer import CongerKappaAnalyzer
        from interrater.analyzers.configs import CongerKappaConfig

        config = CongerKappaConfig(n_resamples=10, random_state=42)
        a = CongerKappaAnalyzer(_make_ratings(3), config)
        result = a.estimate()

        assert result.balance_profile is a.balance_profile

    def test_scott_balance_profile_in_result(self):
        from interrater.analyzers.scott_pi_analyzer import ScottPiAnalyzer
        from interrater.analyzers.configs import ScottPiConfig

        config = ScottPiConfig(n_resamples=10, random_state=42)
        a = ScottPiAnalyzer(_make_ratings(2), config)
        result = a.estimate()

        assert result.balance_profile is a.balance_profile

# ------------------------------------------------------------------ #
# Bootstrap summary with failed draws                                  #
# ------------------------------------------------------------------ #


class TestBootstrapSummaryWithFailedDraws:
    """A draw whose coefficient is undefined must not poison the summary.

    Six subjects, one of them with a disagreement: a resample that misses
    it has every rating in one category, so its coefficient is NaN. That
    happens in (5/6)^6 = 33% of draws.
    """

    def _result(self):
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs.fleiss_kappa_config import FleissKappaConfig

        cats = UnorderedCategories(names=("A", "B"), labels={"A": "A", "B": "B"})
        sem = RatingsSemantics(raters=3, categories=cats)
        index = np.zeros((6, 3), dtype=np.int8)
        index[0] = [1, 1, 0]
        ratings = clean_ratings(category_index=index, semantics=sem)
        config = FleissKappaConfig(n_resamples=1000, random_state=42)
        return FleissKappaAnalyzer(ratings, config).estimate()

    def test_summary_uses_the_usable_draws(self):
        result = self._result()
        draws = result.confidence_interval.draws
        assert result.confidence_interval.n_failed == 329
        d = result.summary()
        assert d["bootstrap_draws_mean"] == pytest.approx(np.nanmean(draws))
        assert d["bootstrap_se"] == pytest.approx(np.nanstd(draws, ddof=1))
        assert round(d["bootstrap_draws_mean"], 3) == 0.394
        assert round(d["bootstrap_se"], 3) == 0.062


# ------------------------------------------------------------------ #
# CI method stored in result                                           #
# ------------------------------------------------------------------ #


class TestCiMethodInResult:
    """Result carries the ci_method from config."""

    def test_percentile_method_in_result(self):
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        config = FleissKappaConfig(
            n_resamples=10, random_state=42, ci_method="percentile"
        )
        a = FleissKappaAnalyzer(_make_ratings(3), config)
        result = a.estimate()
        assert result.ci_method == "percentile"

    def test_bca_method_in_result(self):
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        config = FleissKappaConfig(
            n_resamples=10, random_state=42, ci_method="bca"
        )
        a = FleissKappaAnalyzer(_make_ratings(3), config)
        result = a.estimate()
        assert result.ci_method == "bca"

    def test_parametric_null_method_in_result(self):
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        with pytest.warns(UserWarning):
            config = FleissKappaConfig(
                ci_method="parametric_null", random_state=42
            )
            a = FleissKappaAnalyzer(_make_ratings(3), config)
            result = a.estimate()
        assert result.ci_method == "parametric_null"


class TestParametricCIResultMethods:
    """
    CIResult checks the method asked for and the method that ran, for every
    interval; here on a parametric one, whose only method is parametric_null.
    """

    @staticmethod
    def _ci(**fields):
        base = dict(
            lower=0.4, upper=0.6, alpha=0.05,
            method_intended="parametric_null", method_used="parametric_null",
            variance_source="null",
            variance_reference="Fleiss, Nee & Landis (1979), Eq. 12",
        )
        base.update(fields)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            return ParametricCIResult(**base)

    def test_records_its_method(self):
        ci = self._ci()
        assert (ci.method_intended, ci.method_used) == ("parametric_null", "parametric_null")
        assert ci.degraded is False
        assert ci.summary()["method_used"] == "parametric_null"

    def test_bootstrap_method_refused(self):
        with pytest.raises(ValueError, match=r"method_intended must be one of \['parametric_null'\], got 'bca'"):
            self._ci(method_intended="bca", method_used="bca")

    def test_no_bounds_means_no_method_ran(self):
        ci = self._ci(lower=float("nan"), upper=float("nan"), method_used=None)
        assert ci.is_defined is False

    def test_bounds_without_a_method_refused(self):
        with pytest.raises(ValueError, match="bounds are defined if and only if a method ran"):
            self._ci(method_used=None)

    def test_a_method_without_bounds_refused(self):
        with pytest.raises(ValueError, match="bounds are defined if and only if a method ran"):
            self._ci(lower=float("nan"), upper=float("nan"))

    def test_error_prefix(self):
        with pytest.raises(ValueError, match=r"\[ParametricCIResult\] Error: \[CIResult\] Error"):
            self._ci(method_intended="bca", method_used="bca")


# ------------------------------------------------------------------ #
# parametric_null: the two disclosure channels                        #
# ------------------------------------------------------------------ #


class TestResultRecordsTheSeed:
    """The seed in the config reaches the result and its printout."""

    def test_bootstrap_result_carries_and_prints_seed(self):
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        config = FleissKappaConfig(n_resamples=20, random_state=7)
        result = FleissKappaAnalyzer(_make_ratings(3), config).estimate()

        assert result.random_state == 7
        assert result.summary()["random_state"] == 7
        rendered = str(result)
        assert "seed 7" in rendered
        assert "method: percentile" in rendered

    def test_parametric_result_has_no_seed(self):
        """A parametric interval uses no random numbers: the seed is None."""
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        # Both parametric warnings are pinned in TestParametricNullDisclosure
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            config = FleissKappaConfig(ci_method="parametric_null", random_state=7)
            result = FleissKappaAnalyzer(_make_ratings(3), config).estimate()

        assert result.random_state is None
        assert result.summary()["random_state"] is None


class TestParametricNullDisclosure:
    """
    Choosing parametric_null is disclosed twice, saying different things.

    The method is kept because it reproduces published analyses, and it is
    wrong for reporting uncertainty: the null variance is the spread of the
    coefficient at zero, not at the value observed. Keeping a thing that is
    easy to misuse means the disclosure is load-bearing, so it is tested
    rather than assumed.

    The two warnings are deliberately different, and must stay different:

    - the **config** warning names the parameter and its alternatives,
      firing at the moment the caller still knows where the knob is
    - the **interval** warning names how far off the width is, which only
      becomes a useful thing to say once a number exists

    If someone later consolidates them into one message, the test below
    that asserts they differ is what should stop them.
    """

    def _estimate_with_parametric_ci(self):
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        config = FleissKappaConfig(ci_method="parametric_null", random_state=42)
        return FleissKappaAnalyzer(_make_ratings(3), config).estimate()

    def test_both_channels_fire(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            self._estimate_with_parametric_ci()

        sources = [str(w.message).split(":")[0] for w in caught]
        assert "[AnalyzerConfig] Warning" in sources
        assert "[ParametricCIResult] Warning" in sources

    def test_the_two_messages_say_different_things(self):
        """One points at the knob, the other at what the width means.

        Two identical warnings for one call is how people learn to filter
        warnings, which would cost us both.
        """
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            self._estimate_with_parametric_ci()

        by_source = {str(w.message).split(":")[0]: str(w.message) for w in caught}
        config_msg = by_source["[AnalyzerConfig] Warning"]
        interval_msg = by_source["[ParametricCIResult] Warning"]

        assert config_msg != interval_msg
        # The config names the alternatives; the interval does not.
        assert "percentile" in config_msg and "bca" in config_msg
        assert "percentile" not in interval_msg
        # The interval says what its width is scaled as; the config does not.
        assert "scaled as though" in interval_msg
        assert "scaled as though" not in config_msg

    def test_interval_says_so_when_printed(self):
        """Channel three: visible to anyone who prints the result.

        A warning reaches whoever runs the analysis. The string reaches
        whoever reads the output afterwards, which is often not the same
        person -- and the number is what gets copied into a table.
        """
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = self._estimate_with_parametric_ci()

        rendered = str(result)
        assert "null variance" in rendered
        assert "coefficient = 0" in rendered
        assert "reproduction only" in rendered
        assert "method: parametric null" in rendered
        # No draws, so no seed to print
        assert "seed" not in rendered

    def test_direct_construction_warns_too(self):
        """The reproduction recipe is still disclosed.

        A user rebuilding a published interval from variance_functions
        never touches a config, so the config warning never fires for
        them. The interval still tells them what they are holding.
        """
        from interrater.intermediates.results import ParametricCIResult

        with pytest.warns(UserWarning, match="reproduction of the published"):
            ci = ParametricCIResult(
                lower=0.383, upper=0.478, alpha=0.05, method_intended="parametric_null", method_used="parametric_null", variance_source="null", variance_reference="Fleiss, Nee & Landis (1979), Eq. 12",
            )
        assert ci.variance_source == "null"

    def test_invalid_interval_raises_before_warning(self):
        """Validation first, disclosure second.

        An interval that cannot exist should not first be explained.
        """
        from interrater.intermediates.results import ParametricCIResult

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            with pytest.raises(ValueError):
                ParametricCIResult(
                    lower=0.9, upper=0.1, alpha=0.05, method_intended="parametric_null", method_used="parametric_null", variance_source="null", variance_reference="Fleiss, Nee & Landis (1979), Eq. 12",
                )

        assert len(caught) == 0

    def test_bootstrap_path_is_silent(self):
        """The warnings belong to the method, not to running an analysis."""
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            config = FleissKappaConfig(
                n_resamples=250, random_state=42, ci_method="percentile",
            )
            FleissKappaAnalyzer(_make_ratings(3), config).estimate()

        assert not [w for w in caught if "parametric" in str(w.message).lower()]


# ------------------------------------------------------------------ #
# What each result is made of                                          #
# ------------------------------------------------------------------ #


class TestResultsCarryTheirParts:
    """
    Every result carries Po and Pe (or why not), kappa_max (or why not) and
    the agreement profile. The result checks them against its point
    estimate and each other; these tests check the analyzers fill them in.
    """

    def test_fleiss_1971_po_and_pe(self, fleiss_1971_ratings):
        """Fleiss (1971) reports P = 0.556 and Pe = 0.220 for Table 1."""
        from interrater import NotComputed
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        config = FleissKappaConfig(n_resamples=10, random_state=42, ci_method="percentile")
        a = FleissKappaAnalyzer(fleiss_1971_ratings, config).estimate()
        assert a.parts.observed == pytest.approx(0.556, abs=5e-4)
        assert a.parts.chance == pytest.approx(0.220, abs=5e-4)
        assert not a.parts.weighted
        assert isinstance(a.kappa_max, NotComputed)
        assert "pooled" in a.kappa_max.reason
        assert isinstance(a.agreement_profile.rater_marginals, dict)

    def test_weighted_fleiss_parts_say_weighted(self):
        from interrater.analyzers.fleiss_kappa_analyzer import FleissKappaAnalyzer
        from interrater.analyzers.configs import FleissKappaConfig

        config = FleissKappaConfig(n_resamples=10, random_state=42, ci_method="percentile")
        result = FleissKappaAnalyzer(_three_cat_ratings(3, ordered=True), config).estimate()
        assert result.weights_type == "linear"
        assert result.parts.weighted
        assert result.parts.reproduces(result.point_estimate)

    def test_scott_parts(self, two_rater_ratings):
        from interrater import NotComputed
        from interrater.analyzers import ScottPiAnalyzer
        from interrater.analyzers.configs import ScottPiConfig
        from interrater.intermediates.data_profiles import PrevalenceBiasIndex

        config = ScottPiConfig(n_resamples=10, random_state=42, ci_method="percentile")
        a = ScottPiAnalyzer(two_rater_ratings, config).estimate()
        assert not a.parts.weighted
        assert isinstance(a.kappa_max, NotComputed)
        # Two raters, two categories: both indices
        assert isinstance(a.agreement_profile.prevalence_bias, PrevalenceBiasIndex)

    def test_gwet_parts(self, fleiss_1971_ratings):
        """Same Po as Fleiss' kappa on the same data; only Pe differs."""
        from interrater import NotComputed
        from interrater.analyzers import GwetAC1Analyzer
        from interrater.analyzers.configs import GwetAC1Config

        config = GwetAC1Config(n_resamples=10, random_state=42, ci_method="percentile")
        a = GwetAC1Analyzer(fleiss_1971_ratings, config).estimate()
        assert a.parts.observed == pytest.approx(0.556, abs=5e-4)
        assert not a.parts.weighted
        assert isinstance(a.kappa_max, NotComputed)

    def test_brennan_prediger_parts(self, fleiss_1971_ratings):
        from interrater.analyzers import BrennanPredigerAnalyzer
        from interrater.analyzers.configs import BrennanPredigerConfig

        config = BrennanPredigerConfig(n_resamples=10, random_state=42, ci_method="percentile")
        a = BrennanPredigerAnalyzer(fleiss_1971_ratings, config).estimate()
        assert a.parts.chance == pytest.approx(1 / 5)

    def test_weighted_brennan_prediger_parts(self):
        from interrater.analyzers import BrennanPredigerAnalyzer
        from interrater.analyzers.configs import BrennanPredigerConfig

        config = BrennanPredigerConfig(n_resamples=10, random_state=42, ci_method="percentile")
        result = BrennanPredigerAnalyzer(_three_cat_ratings(3, ordered=True), config).estimate()
        assert result.parts.weighted
        assert result.parts.chance == pytest.approx(np.sum(result.weight_matrix) / 9)
        assert result.parts.reproduces(result.point_estimate)

    def test_krippendorff_parts(self, fleiss_1971_ratings):
        from interrater import NotComputed
        from interrater.analyzers import KrippendorffAlphaAnalyzer
        from interrater.analyzers.configs import KrippendorffAlphaConfig

        config = KrippendorffAlphaConfig(n_resamples=10, random_state=42, ci_method="percentile")
        a = KrippendorffAlphaAnalyzer(fleiss_1971_ratings, config).estimate()
        assert a.parts.kind == "disagreement"
        assert not a.parts.weighted
        assert isinstance(a.kappa_max, NotComputed)

    def test_weighted_krippendorff_parts(self):
        from interrater.analyzers import KrippendorffAlphaAnalyzer
        from interrater.analyzers.configs import KrippendorffAlphaConfig

        config = KrippendorffAlphaConfig(n_resamples=10, random_state=42, ci_method="percentile")
        result = KrippendorffAlphaAnalyzer(_three_cat_ratings(3, ordered=True), config).estimate()
        assert result.parts.weighted
        assert result.parts.reproduces(result.point_estimate)

    def test_krippendorff_parts_on_unbalanced_data(self):
        """Where De and the profile's shares part ways; the parts still rebuild alpha."""
        from interrater.analyzers import KrippendorffAlphaAnalyzer
        from interrater.analyzers.configs import KrippendorffAlphaConfig

        config = KrippendorffAlphaConfig(n_resamples=10, random_state=42, ci_method="percentile")
        result = KrippendorffAlphaAnalyzer(_three_cat_ratings(3, unbalanced=True), config).estimate()
        assert not result.balance_profile.is_balanced
        assert result.parts.reproduces(result.point_estimate)

    def test_cohen_parts_and_ceiling(self, two_rater_ratings):
        from interrater.analyzers import CohenKappaAnalyzer
        from interrater.analyzers.configs import CohenKappaConfig

        config = CohenKappaConfig(n_resamples=10, random_state=42, ci_method="percentile")
        result = CohenKappaAnalyzer(two_rater_ratings, config).estimate()
        p_a, p_b = (
            np.array(list(row.values()))
            for row in result.agreement_profile.rater_marginals.values()
        )
        assert result.parts.chance == pytest.approx(float((p_a * p_b).sum()))
        pe = result.parts.chance
        assert result.kappa_max == pytest.approx((np.minimum(p_a, p_b).sum() - pe) / (1 - pe))
        assert result.point_estimate <= result.kappa_max

    def test_weighted_cohen_ceiling_from_the_linear_program(self):
        from interrater.analyzers import CohenKappaAnalyzer
        from interrater.analyzers.agreement_functions import cohen_kappa_max
        from interrater.analyzers.configs import CohenKappaConfig

        config = CohenKappaConfig(n_resamples=10, random_state=42, ci_method="percentile")
        analyzer = CohenKappaAnalyzer(_three_cat_ratings(2, ordered=True), config)
        result = analyzer.estimate()
        p_a, p_b = analyzer._compute_marginals()
        assert result.parts.weighted
        assert result.kappa_max == pytest.approx(cohen_kappa_max(p_a, p_b, analyzer.weights))
        assert result.point_estimate <= result.kappa_max

    def test_conger_pair_gets_cohens_ceiling(self, two_rater_ratings):
        from interrater.analyzers import CohenKappaAnalyzer, CongerKappaAnalyzer
        from interrater.analyzers.configs import CohenKappaConfig, CongerKappaConfig

        cohen = CohenKappaAnalyzer(
            two_rater_ratings, CohenKappaConfig(n_resamples=10, random_state=42, ci_method="percentile"),
        ).estimate()
        conger = CongerKappaAnalyzer(
            two_rater_ratings, CongerKappaConfig(n_resamples=10, random_state=42, ci_method="percentile"),
        ).estimate()
        assert conger.point_estimate == pytest.approx(cohen.point_estimate)
        assert conger.parts.chance == pytest.approx(cohen.parts.chance)
        assert conger.kappa_max == pytest.approx(cohen.kappa_max)

    def test_conger_panel_has_no_ceiling(self, three_rater_ratings):
        from interrater import NotComputed
        from interrater.analyzers import CongerKappaAnalyzer
        from interrater.analyzers.configs import CongerKappaConfig

        config = CongerKappaConfig(n_resamples=10, random_state=42, ci_method="percentile")
        result = CongerKappaAnalyzer(three_rater_ratings, config).estimate()
        assert isinstance(result.kappa_max, NotComputed)
        assert "3 or more raters" in result.kappa_max.reason
        assert result.parts.reproduces(result.point_estimate)

    def test_light_pairs(self, three_rater_ratings):
        """Each pair's kappa is Cohen's on that pair; their mean is Light's."""
        from interrater import NotComputed
        from interrater.analyzers import LightKappaAnalyzer
        from interrater.analyzers.agreement_functions import cohen_kappa
        from interrater.analyzers.configs import LightKappaConfig

        config = LightKappaConfig(n_resamples=10, random_state=42, ci_method="percentile")
        analyzer = LightKappaAnalyzer(three_rater_ratings, config)
        result = analyzer.estimate()
        assert isinstance(result.parts, NotComputed)
        assert isinstance(result.kappa_max, NotComputed)
        # Keyed by position in rater_profile, as permutation results are
        assert list(result.pair_parts) == [(0, 1), (0, 2), (1, 2)]
        kappas = []
        for pair, parts in result.pair_parts.items():
            i, j = pair
            pair_data = analyzer.estimator_input.select_raters(np.array([i, j]))
            assert parts.compute_coefficient() == pytest.approx(cohen_kappa(pair_data))
            assert parts.compute_coefficient() <= result.pair_kappa_max[pair] + 1e-12
            kappas.append(parts.compute_coefficient())
        assert result.point_estimate == pytest.approx(np.mean(kappas))


class TestCongerNeedsCompleteData:
    """Conger (1980): every rater rates every subject; anything else is refused."""

    @staticmethod
    def _config():
        from interrater.analyzers.configs import CongerKappaConfig

        return CongerKappaConfig(n_resamples=10, random_state=42, ci_method="percentile")

    def test_missing_ratings_refused(self):
        from interrater.analyzers import CongerKappaAnalyzer

        ratings = _three_cat_ratings(3, unbalanced=True)  # five subjects lose a rater
        with pytest.raises(ValueError, match="5 missing ratings in 5 subjects") as caught:
            CongerKappaAnalyzer(ratings, self._config())
        message = str(caught.value)
        assert message.startswith("[CongerKappaAnalyzer] Error")
        assert "Conger 1980" in message
        assert "Krippendorff's alpha" in message
        assert "pairwise permutation" in message
        assert "balanced_data_only: false" in message

    def test_balanced_but_incomplete_refused(self):
        """Same number of ratings per subject, different raters: still refused."""
        from interrater import EMPTY
        from interrater.analyzers import CongerKappaAnalyzer

        e = EMPTY
        index = np.array([[0, 0, e], [1, e, 1], [e, 1, 0], [1, 1, e]], dtype=np.int8)
        semantics = RatingsSemantics(raters=3, categories=UnorderedCategories(("a", "b")))
        with pytest.raises(ValueError, match="4 missing ratings in 4 subjects"):
            CongerKappaAnalyzer(clean_ratings(category_index=index, semantics=semantics), self._config())

    def test_complete_data_runs(self):
        from interrater.analyzers import CongerKappaAnalyzer

        result = CongerKappaAnalyzer(_three_cat_ratings(3), self._config()).estimate()
        assert result.rater_profile.fill_rate == 1.0


class TestLightNeedsCompleteData:
    """Light (1971): every rater rates every subject; anything else is refused."""

    @staticmethod
    def _config():
        from interrater.analyzers.configs import LightKappaConfig

        return LightKappaConfig(n_resamples=10, random_state=42, ci_method="percentile")

    def test_missing_ratings_refused(self):
        from interrater.analyzers import LightKappaAnalyzer

        ratings = _three_cat_ratings(3, unbalanced=True)  # five subjects lose a rater
        with pytest.raises(ValueError, match="5 missing ratings in 5 subjects") as caught:
            LightKappaAnalyzer(ratings, self._config())
        message = str(caught.value)
        assert message.startswith("[LightKappaAnalyzer] Error")
        assert "Light 1971" in message
        assert "pairwise permutation" in message

    def test_balanced_but_incomplete_refused(self):
        """Same number of ratings per subject, different raters: still refused."""
        from interrater import EMPTY
        from interrater.analyzers import LightKappaAnalyzer

        e = EMPTY
        index = np.array([[0, 0, e], [1, e, 1], [e, 1, 0], [1, 1, e]], dtype=np.int8)
        semantics = RatingsSemantics(raters=3, categories=UnorderedCategories(("a", "b")))
        with pytest.raises(ValueError, match="4 missing ratings in 4 subjects"):
            LightKappaAnalyzer(clean_ratings(category_index=index, semantics=semantics), self._config())

    def test_complete_data_runs(self):
        from interrater.analyzers import LightKappaAnalyzer

        result = LightKappaAnalyzer(_three_cat_ratings(3), self._config()).estimate()
        assert result.rater_profile.fill_rate == 1.0


_ALL_ANALYZERS = [
    ("CohenKappa", 2), ("ScottPiAnalyzer", 2), ("CongerKappa", 3),
    ("LightKappa", 3), ("FleissKappa", 3), ("GwetAC1", 3),
    ("BrennanPrediger", 3), ("KrippendorffAlpha", 3),
]


def _analyzer_and_config(name: str):
    import interrater.analyzers as analyzers
    import interrater.analyzers.configs as configs

    if name == "ScottPiAnalyzer":
        return analyzers.ScottPiAnalyzer, configs.ScottPiConfig
    return getattr(analyzers, f"{name}Analyzer"), getattr(configs, f"{name}Config")


class TestHypothesisTestSignature:
    """The test's method comes from the config, never from an argument."""

    @pytest.mark.parametrize("name, n_raters", _ALL_ANALYZERS)
    def test_method_comes_from_the_config(self, name, n_raters):
        """hypothesis_test() takes no arguments, on the base and every leaf:
        the method is config.hypothesis_test_config.method. The base used to
        declare a method argument that no analyzer accepted."""
        import inspect

        from interrater.analyzers.analyzer import Analyzer

        analyzer_cls, _ = _analyzer_and_config(name)
        for cls in (Analyzer, analyzer_cls):
            assert list(inspect.signature(cls.hypothesis_test).parameters) == ["self"], cls


class TestPermutationTestRecordsHowItRan:
    """
    A permutation result records its scheme and seed, so the test can be
    rerun from the result alone; a parametric result records neither.
    """

    @pytest.mark.parametrize("name, n_raters", _ALL_ANALYZERS)
    @pytest.mark.parametrize("scheme", ["within_rater_shuffle", "pool_and_redistribute"])
    def test_every_analyzer_records_scheme_and_seed(self, name, n_raters, scheme):
        from interrater.analyzers.configs.hypothesis_test_config import (
            HypothesisTestConfig,
        )

        analyzer_cls, config_cls = _analyzer_and_config(name)
        ht = HypothesisTestConfig(
            method="permutation", scheme=scheme, n_resamples=20, random_state=7,
        )
        result = analyzer_cls(
            _three_cat_ratings(n_raters), config_cls(hypothesis_test_config=ht),
        ).hypothesis_test()
        assert (result.scheme, result.random_state) == (scheme, 7)
        assert f"{scheme}, seed 7" in str(result)

    def test_rerun_from_the_result_gives_the_same_draws(self):
        """The recorded scheme and seed are enough to reproduce the null distribution."""
        from interrater.analyzers.configs.hypothesis_test_config import (
            HypothesisTestConfig,
        )

        analyzer_cls, config_cls = _analyzer_and_config("FleissKappa")
        ratings = _three_cat_ratings(3)
        first = analyzer_cls(ratings, config_cls(hypothesis_test_config=HypothesisTestConfig(
            method="permutation", scheme="pool_and_redistribute", n_resamples=30, random_state=3,
        ))).hypothesis_test()
        again = analyzer_cls(ratings, config_cls(hypothesis_test_config=HypothesisTestConfig(
            method=first.method, scheme=first.scheme, n_resamples=first.n_resamples,
            random_state=first.random_state, alternative=first.alternative,
        ))).hypothesis_test()
        np.testing.assert_array_equal(first.null_distribution, again.null_distribution)
        assert first.p_value == again.p_value

    def test_parametric_records_neither(self, request):
        result = _ht_analyzer("fleiss_parametric", request).hypothesis_test()
        assert result.scheme is None and result.random_state is None


class TestScottPiAfterInjection:
    """Scott's pi checks for two raters after the injection, which can add raters."""

    def test_injected_third_rater_refused(self):
        from interrater.analyzers import ScottPiAnalyzer
        from interrater.analyzers.configs import ScottPiConfig
        from interrater.injectors.configs.pooled_injector_config import (
            PooledInjectorConfig,
        )

        with pytest.raises(ValueError, match="exactly 2 raters, got 3"):
            ScottPiAnalyzer(
                _three_cat_ratings(2),
                ScottPiConfig(injection=PooledInjectorConfig(), n_resamples=10),
            )


class TestParametricResultsNameTheirVariance:
    """Every parametric interval and test says which published formula it used."""

    @pytest.mark.parametrize("name, n_raters, source", [
        ("FleissKappa", 3, "Fleiss, Nee & Landis (1979), Eq. 12"),
        ("ScottPiAnalyzer", 2, "Fleiss, Nee & Landis (1979), Eq. 12"),
        ("CohenKappa", 2, "Fleiss, Cohen & Everitt (1969), Eq. 14"),
    ])
    def test_source_recorded(self, name, n_raters, source):
        import warnings
        from interrater.analyzers.configs.hypothesis_test_config import (
            HypothesisTestConfig,
        )

        analyzer_cls, config_cls = _analyzer_and_config(name)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            config = config_cls(
                ci_method="parametric_null",
                hypothesis_test_config=HypothesisTestConfig(method="parametric_null"),
            )
            analyzer = analyzer_cls(_three_cat_ratings(n_raters), config)
            assert analyzer.estimate().confidence_interval.variance_reference == source
            assert analyzer.hypothesis_test().null_variance_reference == source


class TestResultsCarryTheRaters:
    """
    Every result holds a RaterProfile naming its raters.
    """

    @pytest.mark.parametrize("name, n_raters", _ALL_ANALYZERS)
    def test_from_ratings(self, name, n_raters):
        from interrater.intermediates.data_profiles import RaterProfile

        analyzer_cls, config_cls = _analyzer_and_config(name)
        result = analyzer_cls(
            _three_cat_ratings(n_raters), config_cls(n_resamples=20, random_state=42),
        ).estimate()
        assert isinstance(result.rater_profile, RaterProfile)
        assert result.rater_profile.n_raters == n_raters
        assert result.rater_profile.n_subjects == result.balance_profile.n_subjects

class TestOneEstimate:
    """
    estimate() is written once, on Analyzer. Each analyzer supplies the
    coefficient and its result; none writes its own estimate(). _result is
    what a permutation analysis will call for each pair or subset, so it
    must give exactly what estimate() gives from the same point, interval
    and draws.
    """

    @pytest.mark.parametrize("name, n_raters", _ALL_ANALYZERS)
    def test_no_analyzer_writes_its_own_estimate(self, name, n_raters):
        analyzer_cls, _ = _analyzer_and_config(name)
        assert "estimate" not in vars(analyzer_cls)
        assert "_compute_ci" not in vars(analyzer_cls)
        assert "_result" in vars(analyzer_cls)

    @pytest.mark.parametrize("name, n_raters", _ALL_ANALYZERS)
    def test_result_matches_estimate(self, name, n_raters):
        analyzer_cls, config_cls = _analyzer_and_config(name)
        analyzer = analyzer_cls(
            _three_cat_ratings(n_raters),
            config_cls(n_resamples=50, random_state=42, ci_method="percentile"),
        )
        result = analyzer.estimate()
        again = analyzer._result(result.point_estimate, result.confidence_interval)
        assert type(again) is type(result)
        assert str(again) == str(result)
        assert again.summary() == result.summary()


from interrater import (  # noqa: E402
    BrennanPredigerAnalyzer, BrennanPredigerConfig, CohenKappaAnalyzer,
    CohenKappaConfig, FleissKappaAnalyzer, FleissKappaConfig, GwetAC1Analyzer,
    GwetAC1Config, KrippendorffAlphaAnalyzer, KrippendorffAlphaConfig,
)


class TestTwoOrderedCategories:
    """
    With two categories, linear and quadratic weights are the identity: no
    category sits between the two, so there is no partial credit and the
    weighted coefficient equals the unweighted one. The result still carries
    the weighting that was declared.
    """

    _GROUP = [
        (FleissKappaAnalyzer, FleissKappaConfig),
        (GwetAC1Analyzer, GwetAC1Config),
        (BrennanPredigerAnalyzer, BrennanPredigerConfig),
        (KrippendorffAlphaAnalyzer, KrippendorffAlphaConfig),
    ]

    @staticmethod
    def _ratings(categories, n_raters):
        index = np.random.default_rng(7).integers(0, 2, size=(40, n_raters)).astype(np.int8)
        raters = [f"r{i}" for i in range(n_raters)]
        return clean_ratings(
            category_index=index,
            semantics=RatingsSemantics(raters=raters, categories=categories),
        )

    @pytest.mark.parametrize("weighting", ["linear", "quadratic"])
    @pytest.mark.parametrize("analyzer_cls, config_cls", _GROUP)
    def test_group_coefficients(self, analyzer_cls, config_cls, weighting):
        from interrater.semantics.categories import OrderedCategories
        names = ("no", "yes")
        ordered = self._ratings(OrderedCategories(names, weighting=weighting), 3)
        plain = self._ratings(UnorderedCategories(names), 3)
        config = config_cls(n_resamples=50)
        result = analyzer_cls(ordered, config).estimate()
        assert result.weights_type == weighting
        assert result.parts.weighted is True
        expected = analyzer_cls(plain, config).estimate().point_estimate
        assert result.point_estimate == pytest.approx(expected, abs=1e-12)

    @pytest.mark.parametrize("weighting", ["linear", "quadratic"])
    def test_cohen_ordered(self, weighting):
        from interrater.semantics.categories import OrderedCategories
        names = ("no", "yes")
        ordered = self._ratings(OrderedCategories(names, weighting=weighting), 2)
        plain = self._ratings(UnorderedCategories(names), 2)
        config = CohenKappaConfig(n_resamples=50)
        result = CohenKappaAnalyzer(ordered, config).estimate()
        assert result.weights_type == weighting
        expected = CohenKappaAnalyzer(plain, config).estimate().point_estimate
        assert result.point_estimate == pytest.approx(expected, abs=1e-12)

    def test_cohen_identity_custom_matrix(self):
        """A declared identity matrix is labeled custom and gives the unweighted number."""
        from interrater.semantics.categories import WeightedCategories
        names = ("no", "yes")
        weighted = self._ratings(WeightedCategories(names, weights=[[1.0, 0.0], [0.0, 1.0]]), 2)
        plain = self._ratings(UnorderedCategories(names), 2)
        config = CohenKappaConfig(n_resamples=50)
        result = CohenKappaAnalyzer(weighted, config).estimate()
        assert result.weights_type == "custom"
        expected = CohenKappaAnalyzer(plain, config).estimate().point_estimate
        assert result.point_estimate == pytest.approx(expected, abs=1e-12)


class TestCohenConstantRater:
    """
    One rater uses a single category: Cohen's kappa is 0 and its null
    variance is 0. The parametric test and interval are refused instead of
    printing an infinite z; the permutation test still answers.
    """

    @staticmethod
    def _ratings():
        index = np.array(
            [[0, 0], [0, 1], [0, 2], [0, 1], [0, 1], [0, 0]], dtype=np.int8
        )
        return clean_ratings(
            category_index=index,
            semantics=RatingsSemantics(
                raters=["a", "b"], categories=UnorderedCategories(("x", "y", "z")),
            ),
        )

    def test_parametric_test_refused(self):
        from interrater import HypothesisTestConfig
        config = CohenKappaConfig(
            n_resamples=50,
            hypothesis_test_config=HypothesisTestConfig(method="parametric_null"),
        )
        with pytest.raises(ValueError, match="null variance is zero"):
            CohenKappaAnalyzer(self._ratings(), config).hypothesis_test()

    def test_parametric_interval_refused(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            config = CohenKappaConfig(ci_method="parametric_null")
        with pytest.raises(ValueError, match="null variance is zero"):
            CohenKappaAnalyzer(self._ratings(), config).estimate()

    def test_permutation_test_still_answers(self):
        from interrater import HypothesisTestConfig
        config = CohenKappaConfig(
            n_resamples=50,
            hypothesis_test_config=HypothesisTestConfig(
                method="permutation", n_resamples=200, alternative="greater",
            ),
        )
        result = CohenKappaAnalyzer(self._ratings(), config).hypothesis_test()
        assert result.p_value == 1.0
        assert result.reject_null is False


from interrater import (  # noqa: E402
    CongerKappaAnalyzer, CongerKappaConfig, HypothesisTestConfig,
    LightKappaAnalyzer, LightKappaConfig, ScottPiAnalyzer, ScottPiConfig,
)


class TestEveryRatingInOneCategory:
    """
    With every rating in one category, chance agreement is complete and a
    kappa-type coefficient is 0/0. The analyzer stops with that reason
    instead of returning NaN with an empty interval. Gwet's AC1 and
    Brennan-Prediger are defined there and give 1.
    """

    @staticmethod
    def _ratings(n_raters):
        sem = RatingsSemantics(
            raters=[f"r{i}" for i in range(n_raters)],
            categories=UnorderedCategories(("include", "exclude")),
        )
        return Ratings(np.ones((20, n_raters), dtype=np.int16), sem)

    _UNDEFINED = [
        (FleissKappaAnalyzer, FleissKappaConfig, 3),
        (ScottPiAnalyzer, ScottPiConfig, 2),
        (CohenKappaAnalyzer, CohenKappaConfig, 2),
        (CongerKappaAnalyzer, CongerKappaConfig, 3),
        (LightKappaAnalyzer, LightKappaConfig, 3),
        (KrippendorffAlphaAnalyzer, KrippendorffAlphaConfig, 3),
    ]

    @pytest.mark.parametrize("analyzer, config, n_raters", _UNDEFINED,
                             ids=[a.__name__ for a, _, _ in _UNDEFINED])
    def test_estimate_refused_with_reason(self, analyzer, config, n_raters):
        with pytest.raises(ValueError, match=r"every rating is in one category \('exclude'\)") as info:
            analyzer(self._ratings(n_raters), config(n_resamples=20)).estimate()
        assert str(info.value).startswith(f"[{analyzer.__name__}] Error")
        assert "Gwet's AC1 and Brennan-Prediger are defined here" in str(info.value)

    @pytest.mark.parametrize("analyzer, config, n_raters", _UNDEFINED,
                             ids=[a.__name__ for a, _, _ in _UNDEFINED])
    def test_permutation_test_refused_with_reason(self, analyzer, config, n_raters):
        test = HypothesisTestConfig(method="permutation", n_resamples=20)
        with pytest.raises(ValueError, match="every rating is in one category"):
            analyzer(self._ratings(n_raters), config(n_resamples=20, hypothesis_test_config=test)).hypothesis_test()

    @pytest.mark.parametrize("analyzer, config", [
        (FleissKappaAnalyzer, FleissKappaConfig), (CohenKappaAnalyzer, CohenKappaConfig),
    ])
    def test_parametric_test_refused_with_reason(self, analyzer, config):
        n_raters = 3 if analyzer is FleissKappaAnalyzer else 2
        test = HypothesisTestConfig(method="parametric_null")
        with pytest.raises(ValueError, match="every rating is in one category"):
            analyzer(self._ratings(n_raters), config(n_resamples=20, hypothesis_test_config=test)).hypothesis_test()

    @pytest.mark.parametrize("analyzer, config", [
        (GwetAC1Analyzer, GwetAC1Config), (BrennanPredigerAnalyzer, BrennanPredigerConfig),
    ])
    def test_gwet_and_brennan_prediger_give_one(self, analyzer, config):
        assert analyzer(self._ratings(3), config(n_resamples=20)).estimate().point_estimate == 1.0

