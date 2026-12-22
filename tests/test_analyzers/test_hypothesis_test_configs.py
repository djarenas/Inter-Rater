"""Tests for analyzers/configs/hypothesis_test_configs/.

One test file for the sub-package, organized by class, following the
inheritance hierarchy.
"""

from __future__ import annotations

import dataclasses

import pytest

from interrater.analyzers.coefficient_support import (
    ALL_COEFFICIENTS,
    PARAMETRIC_NULL_COEFFICIENTS,
)
from interrater.analyzers.configs.hypothesis_test_configs import (
    BootstrapWaldTestConfig,
    FixedProbabilityGuessTestConfig,
    HypothesisTestConfig,
    MonteCarloTestConfig,
    NormalTheoryTestConfig,
    ParametricNullTestConfig,
    PermutationTestConfig,
    PoolAndRedistributeTestConfig,
    SimulatedNullTestConfig,
    UniformGuessTestConfig,
    WaldTestConfig,
    WithinRaterShuffleTestConfig,
)
from interrater.intermediates.results.analyzer_results import (
    COEFFICIENT_RESULTS,
)

LEAVES = {
    "parametric_null": ParametricNullTestConfig,
    "bootstrap_wald": BootstrapWaldTestConfig,
    "within_rater_shuffle": WithinRaterShuffleTestConfig,
    "pool_and_redistribute": PoolAndRedistributeTestConfig,
    "uniform_guess": UniformGuessTestConfig,
    "fixed_probability_guess": FixedProbabilityGuessTestConfig,
}
ABSTRACT = [
    HypothesisTestConfig,
    NormalTheoryTestConfig,
    WaldTestConfig,
    SimulatedNullTestConfig,
    PermutationTestConfig,
    MonteCarloTestConfig,
]
EXTRA = {"fixed_probability_guess": {"probabilities": {"a": 0.3, "b": 0.7}}}


def build(tester_method, coefficient="fleiss_kappa", **settings):
    data = {"tester_method": tester_method, **EXTRA.get(tester_method, {})}
    data.update(settings)
    return HypothesisTestConfig.build_from_dict(data, coefficient)


# ============================================================== #
#  HypothesisTestConfig (base)                                   #
# ============================================================== #


class TestHypothesisTestConfig:

    def test_every_leaf_is_registered(self):
        assert HypothesisTestConfig._LEAVES == LEAVES

    @pytest.mark.parametrize("method", sorted(LEAVES))
    def test_build_from_dict_picks_the_leaf(self, method):
        config = build(method)
        assert type(config) is LEAVES[method]
        assert config.TESTER_METHOD == method

    def test_default_is_within_rater_shuffle(self):
        config = HypothesisTestConfig.build_from_dict({}, "fleiss_kappa")
        assert type(config) is WithinRaterShuffleTestConfig

    def test_a_leaf_builds_itself_by_default(self):
        config = UniformGuessTestConfig.build_from_dict({}, "gwet_ac1")
        assert type(config) is UniformGuessTestConfig

    def test_defaults(self):
        config = build("parametric_null")
        assert (config.alternative, config.alpha) == ("greater", 0.05)

    @pytest.mark.parametrize("cls", ABSTRACT)
    def test_abstract_classes_refuse_to_build(self, cls):
        with pytest.raises(TypeError, match="is abstract"):
            cls(coefficient_name="fleiss_kappa")

    def test_leaf_without_supported_coefficients_is_refused(self):
        with pytest.raises(TypeError, match="SUPPORTED_COEFFICIENTS"):
            @dataclasses.dataclass(frozen=True, kw_only=True)
            class Broken(NormalTheoryTestConfig):
                TESTER_METHOD = "broken"

    def test_old_method_and_scheme_keys_are_refused(self):
        with pytest.raises(ValueError, match="replaced in 2.3.0"):
            HypothesisTestConfig.build_from_dict(
                {"method": "permutation", "scheme": "within_rater_shuffle"},
                "fleiss_kappa",
            )

    def test_unknown_tester_method_is_refused(self):
        with pytest.raises(ValueError, match="unknown tester_method"):
            build("shuffle_everything")

    def test_a_branch_refuses_a_leaf_of_another_branch(self):
        with pytest.raises(ValueError, match="does not build a"):
            PermutationTestConfig.build_from_dict(
                {"tester_method": "uniform_guess"}, "fleiss_kappa"
            )

    def test_unknown_key_is_refused_with_a_suggestion(self):
        with pytest.raises(ValueError, match="did you mean 'alpha'"):
            build("within_rater_shuffle", alpah=0.1)

    def test_misspelled_tester_method_gets_a_suggestion(self):
        with pytest.raises(ValueError, match="did you mean 'tester_method'"):
            HypothesisTestConfig.build_from_dict(
                {"tester_metod": "uniform_guess"}, "fleiss_kappa"
            )

    def test_hidden_fields_are_not_offered_as_valid_keys(self):
        with pytest.raises(ValueError) as info:
            build("parametric_null", alpah=0.1)
        assert "n_resamples" not in str(info.value)

    def test_coefficient_name_is_not_a_yaml_key(self):
        with pytest.raises(ValueError, match="unknown key"):
            build("parametric_null", coefficient_name="cohen_kappa")

    def test_mapping_required(self):
        with pytest.raises(TypeError, match="expected a mapping"):
            HypothesisTestConfig.build_from_dict(["x"], "fleiss_kappa")

    @pytest.mark.parametrize("alternative", ["greater", "less", "two-sided"])
    def test_alternatives(self, alternative):
        assert build("uniform_guess", alternative=alternative).alternative == (
            alternative
        )

    def test_bad_alternative(self):
        with pytest.raises(ValueError, match="alternative must be one of"):
            build("uniform_guess", alternative="two_sided")

    @pytest.mark.parametrize("alpha", [0, 1, 1.5, -0.1])
    def test_alpha_out_of_range(self, alpha):
        with pytest.raises(ValueError, match="alpha must be in"):
            build("uniform_guess", alpha=alpha)

    @pytest.mark.parametrize("alpha", [True, "0.05", None])
    def test_alpha_type(self, alpha):
        with pytest.raises(TypeError, match="alpha must be a number"):
            build("uniform_guess", alpha=alpha)

    def test_unknown_coefficient_is_refused(self):
        with pytest.raises(ValueError, match="hypothesis tests take one of"):
            build("within_rater_shuffle", coefficient="individual_marginal")

    def test_summary(self):
        assert build("parametric_null", alternative="less").summary() == {
            "tester_method": "parametric_null",
            "coefficient_name": "fleiss_kappa",
            "alternative": "less",
            "alpha": 0.05,
        }

    def test_frozen(self):
        config = build("uniform_guess")
        with pytest.raises(dataclasses.FrozenInstanceError):
            config.alpha = 0.1

    def test_build_from_yaml(self, tmp_path):
        path = tmp_path / "test.yaml"
        path.write_text(
            "tester_method: pool_and_redistribute\nn_resamples: 200\n",
            encoding="utf-8",
        )
        config = HypothesisTestConfig.build_from_yaml(str(path), "scott_pi")
        assert type(config) is PoolAndRedistributeTestConfig
        assert config.n_resamples == 200

    def test_all_coefficients_matches_the_results(self):
        assert ALL_COEFFICIENTS == set(COEFFICIENT_RESULTS)


# ============================================================== #
#  Normal-theory leaves                                          #
# ============================================================== #


class TestParametricNullTestConfig:

    @pytest.mark.parametrize(
        "coefficient", sorted(PARAMETRIC_NULL_COEFFICIENTS)
    )
    def test_supported(self, coefficient):
        assert build("parametric_null", coefficient).coefficient_name == (
            coefficient
        )

    @pytest.mark.parametrize(
        "coefficient", sorted(ALL_COEFFICIENTS - PARAMETRIC_NULL_COEFFICIENTS)
    )
    def test_others_are_refused_with_the_alternatives(self, coefficient):
        with pytest.raises(ValueError) as info:
            build("parametric_null", coefficient)
        message = str(info.value)
        assert "published null variance" in message
        assert "within_rater_shuffle" in message

    @pytest.mark.parametrize("key", ["n_resamples", "random_state"])
    def test_draw_settings_refused_with_a_reason(self, key):
        with pytest.raises(ValueError, match=f"{key} does not apply"):
            build("parametric_null", **{key: 5})

    def test_draw_settings_refused_when_built_directly(self):
        with pytest.raises(ValueError, match="draws nothing"):
            ParametricNullTestConfig(
                coefficient_name="cohen_kappa", n_resamples=100
            )


class TestBootstrapWaldTestConfig:

    @pytest.mark.parametrize("coefficient", sorted(ALL_COEFFICIENTS))
    def test_every_coefficient(self, coefficient):
        assert build("bootstrap_wald", coefficient).coefficient_name == (
            coefficient
        )

    @pytest.mark.parametrize("key", ["n_resamples", "random_state"])
    def test_draw_settings_point_to_the_analyzer_config(self, key):
        with pytest.raises(ValueError, match="analyzer config"):
            build("bootstrap_wald", **{key: 5})

    def test_summary_leaves_out_hidden_fields(self):
        assert "n_resamples" not in build("bootstrap_wald").summary()


# ============================================================== #
#  Simulated-null leaves                                         #
# ============================================================== #


SIMULATED = [
    "within_rater_shuffle",
    "pool_and_redistribute",
    "uniform_guess",
    "fixed_probability_guess",
]


class TestSimulatedNullTestConfig:

    @pytest.mark.parametrize("method", SIMULATED)
    def test_defaults(self, method):
        config = build(method)
        assert (config.n_resamples, config.random_state) == (5000, 42)

    @pytest.mark.parametrize("method", SIMULATED)
    @pytest.mark.parametrize("coefficient", sorted(ALL_COEFFICIENTS))
    def test_every_coefficient(self, method, coefficient):
        assert build(method, coefficient).coefficient_name == coefficient

    @pytest.mark.parametrize("key,value", [
        ("n_resamples", 0), ("random_state", -1),
    ])
    def test_ranges(self, key, value):
        with pytest.raises(ValueError, match=f"{key} must be"):
            build("within_rater_shuffle", **{key: value})

    @pytest.mark.parametrize("key", ["n_resamples", "random_state"])
    @pytest.mark.parametrize("value", [True, 2.0, "5"])
    def test_types(self, key, value):
        with pytest.raises(TypeError, match=f"{key} must be an integer"):
            build("pool_and_redistribute", **{key: value})

    def test_branches(self):
        assert isinstance(build("within_rater_shuffle"), PermutationTestConfig)
        assert isinstance(
            build("pool_and_redistribute"), PermutationTestConfig
        )
        assert isinstance(build("uniform_guess"), MonteCarloTestConfig)
        assert isinstance(
            build("fixed_probability_guess"), MonteCarloTestConfig
        )
        assert isinstance(build("parametric_null"), NormalTheoryTestConfig)
        assert isinstance(build("bootstrap_wald"), WaldTestConfig)


class TestFixedProbabilityGuessTestConfig:

    def test_stored_read_only(self):
        config = build("fixed_probability_guess")
        with pytest.raises(TypeError):
            config.probabilities["a"] = 0.5
        assert config.summary()["probabilities"] == {"a": 0.3, "b": 0.7}

    def test_required(self):
        with pytest.raises(ValueError, match="needs probabilities"):
            HypothesisTestConfig.build_from_dict(
                {"tester_method": "fixed_probability_guess"}, "fleiss_kappa"
            )

    @pytest.mark.parametrize("probabilities,error,match", [
        ({"a": 0.3, "b": 0.6}, ValueError, "sum to 1"),
        ({"a": 0.0, "b": 1.0}, ValueError, "above 0"),
        ({"a": -0.5, "b": 1.5}, ValueError, "above 0"),
        ({"a": True, "b": 0.0}, TypeError, "must be a number"),
        ({1: 0.5, "b": 0.5}, TypeError, "keys must be"),
        ({}, TypeError, "non-empty mapping"),
        ([0.5, 0.5], TypeError, "non-empty mapping"),
    ])
    def test_refused(self, probabilities, error, match):
        with pytest.raises(error, match=match):
            build("fixed_probability_guess", probabilities=probabilities)

    def test_sum_within_rounding(self):
        config = build(
            "fixed_probability_guess",
            probabilities={"a": 0.1, "b": 0.2, "c": 0.7},
        )
        assert set(config.probabilities) == {"a", "b", "c"}
