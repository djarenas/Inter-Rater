"""Tests for intermediates/results/hypothesis_test_results/.

One test file for the sub-package, organized by class, following the
inheritance hierarchy.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest
from scipy import stats

from interrater.analyzers.configs.hypothesis_test_configs import (
    HypothesisTestConfig,
)
from interrater.intermediates.results.hypothesis_test_results import (
    BootstrapWaldTestResult,
    FixedProbabilityGuessTestResult,
    HypothesisTestResult,
    MonteCarloTestResult,
    NormalTheoryTestResult,
    ParametricNullTestResult,
    PermutationTestResult,
    PoolAndRedistributeTestResult,
    SimulatedNullTestResult,
    UniformGuessTestResult,
    WaldTestResult,
    WithinRaterShuffleTestResult,
)

LEAVES = [
    ParametricNullTestResult,
    BootstrapWaldTestResult,
    WithinRaterShuffleTestResult,
    PoolAndRedistributeTestResult,
    UniformGuessTestResult,
    FixedProbabilityGuessTestResult,
]
SIMULATED = [
    WithinRaterShuffleTestResult,
    PoolAndRedistributeTestResult,
    UniformGuessTestResult,
    FixedProbabilityGuessTestResult,
]
ABSTRACT = [
    NormalTheoryTestResult,
    WaldTestResult,
    SimulatedNullTestResult,
    PermutationTestResult,
    MonteCarloTestResult,
]
NULL = np.random.default_rng(0).normal(0.0, 0.05, 1000)


def shared(**changes):
    fields = dict(
        null_hypothesis="H₀: Fleiss' κ = 0",
        coefficient_name="fleiss_kappa",
        weights_type="identity",
        weight_matrix=None,
        point_estimate=0.3,
        alternative="greater",
        alpha=0.05,
    )
    fields.update(changes)
    return fields


def normal_fields(cls, null_mean=0.0, se=0.1, **changes):
    fields = shared(**changes)
    z = (fields["point_estimate"] - null_mean) / se
    p = NormalTheoryTestResult.compute_p_value(z, fields["alternative"])
    fields.update(
        z_statistic=z, standard_error=se, null_mean=null_mean, p_value=p,
        reject_null=p < fields["alpha"],
    )
    if cls is ParametricNullTestResult:
        fields["null_variance_reference"] = (
            "Fleiss, Nee & Landis (1979), Eq. 12"
        )
    else:
        fields.update(
            n_bootstrap_requested=4000, n_bootstrap_usable=3990,
            bootstrap_random_state=42,
        )
    return fields


def simulated_fields(cls, null=NULL, **changes):
    fields = shared(**changes)
    usable = null[~np.isnan(null)]
    point = fields["point_estimate"]
    above = int(np.sum(usable >= point))
    below = int(np.sum(usable <= point))
    p = SimulatedNullTestResult.compute_p_value(
        above, below, usable.size, fields["alternative"]
    )
    fields.update(
        null_distribution=null, n_resamples=null.size,
        n_usable=int(usable.size), n_at_or_above=above,
        n_at_or_below=below, random_state=42, p_value=p,
        reject_null=p < fields["alpha"],
    )
    if cls is FixedProbabilityGuessTestResult:
        fields["probabilities"] = {"a": 0.3, "b": 0.7}
    return fields


def make(cls, **changes):
    if cls in SIMULATED:
        return cls(**simulated_fields(cls, **changes))
    return cls(**normal_fields(cls, **changes))


# ============================================================== #
#  HypothesisTestResult (base)                                   #
# ============================================================== #


class TestHypothesisTestResult:

    @pytest.mark.parametrize("cls", LEAVES)
    def test_leaves_match_the_configs(self, cls):
        assert cls.TESTER_METHOD in HypothesisTestConfig._LEAVES

    def test_every_config_leaf_has_a_result(self):
        assert {c.TESTER_METHOD for c in LEAVES} == set(
            HypothesisTestConfig._LEAVES
        )

    @pytest.mark.parametrize("cls", ABSTRACT)
    def test_abstract_classes_refuse_to_build(self, cls):
        fields = (
            simulated_fields(WithinRaterShuffleTestResult)
            if issubclass(cls, SimulatedNullTestResult)
            else {
                k: v
                for k, v in normal_fields(BootstrapWaldTestResult).items()
                if not k.startswith(("n_bootstrap", "bootstrap"))
            }
        )
        with pytest.raises(TypeError, match="is abstract"):
            cls(**fields)

    @pytest.mark.parametrize("cls", LEAVES)
    def test_every_leaf_builds(self, cls):
        assert make(cls).TESTER_METHOD == cls.TESTER_METHOD

    def test_numpy_nan_point_is_refused(self):
        fields = simulated_fields(UniformGuessTestResult)
        fields["point_estimate"] = np.float32("nan")
        with pytest.raises(ValueError, match="undefined"):
            UniformGuessTestResult(**fields)

    @pytest.mark.parametrize("cls", LEAVES)
    def test_nan_point_is_refused(self, cls):
        with pytest.raises(ValueError, match="undefined"):
            if cls in SIMULATED:
                fields = simulated_fields(cls)
            else:
                fields = normal_fields(cls)
            fields["point_estimate"] = float("nan")
            cls(**fields)

    def test_empty_null_hypothesis(self):
        with pytest.raises(ValueError, match="must state H₀"):
            make(UniformGuessTestResult, null_hypothesis="  ")

    def test_unknown_coefficient(self):
        fields = simulated_fields(UniformGuessTestResult)
        fields["coefficient_name"] = "individual_marginal"
        with pytest.raises(ValueError, match="coefficient_name must be"):
            UniformGuessTestResult(**fields)

    def test_weights_refused_for_an_unweighted_coefficient(self):
        fields = simulated_fields(
            UniformGuessTestResult, coefficient_name="scott_pi",
            weights_type="quadratic", weight_matrix=[[1, 0], [0, 1]],
        )
        with pytest.raises(ValueError):
            UniformGuessTestResult(**fields)

    def test_bad_alternative(self):
        fields = simulated_fields(UniformGuessTestResult)
        fields["alternative"] = "both"
        with pytest.raises(ValueError, match="alternative must be"):
            UniformGuessTestResult(**fields)

    def test_reject_must_agree_with_p(self):
        fields = simulated_fields(UniformGuessTestResult)
        fields["reject_null"] = not fields["reject_null"]
        with pytest.raises(ValueError, match="reject_null is"):
            UniformGuessTestResult(**fields)

    def test_reject_is_bool(self):
        fields = simulated_fields(UniformGuessTestResult)
        fields["reject_null"] = 1
        with pytest.raises(TypeError, match="reject_null must be bool"):
            UniformGuessTestResult(**fields)

    @pytest.mark.parametrize("name,value", [
        ("alpha", True), ("p_value", "0.1"), ("point_estimate", None),
    ])
    def test_number_types(self, name, value):
        fields = simulated_fields(UniformGuessTestResult)
        fields[name] = value
        with pytest.raises(TypeError, match=f"{name} must be a number"):
            UniformGuessTestResult(**fields)

    @pytest.mark.parametrize("cls", LEAVES)
    def test_str_has_h0_method_and_decision(self, cls):
        text = str(make(cls))
        assert text.startswith("H₀: Fleiss' κ = 0, greater p")
        assert f"({cls.TESTER_METHOD}: " in text
        assert text.endswith("reject at α = 0.05")

    def test_tiny_p_prints_a_bound(self):
        text = str(make(ParametricNullTestResult, point_estimate=0.9))
        assert "p < 0.000001" in text

    @pytest.mark.parametrize("cls", LEAVES)
    def test_summary(self, cls):
        summary = make(cls).summary()
        assert summary["tester_method"] == cls.TESTER_METHOD
        assert summary["null_hypothesis"] == "H₀: Fleiss' κ = 0"
        assert "_package_version" in summary
        assert "null_distribution" not in summary

    @pytest.mark.parametrize("cls", LEAVES)
    def test_frozen(self, cls):
        with pytest.raises(dataclasses.FrozenInstanceError):
            make(cls).p_value = 0.5


# ============================================================== #
#  Normal-theory results                                         #
# ============================================================== #


class TestNormalTheoryTestResult:

    def test_z_must_follow(self):
        fields = normal_fields(ParametricNullTestResult)
        fields["z_statistic"] += 0.1
        with pytest.raises(ValueError, match="z_statistic"):
            ParametricNullTestResult(**fields)

    @pytest.mark.parametrize("alternative", ["greater", "less", "two-sided"])
    def test_p_must_follow(self, alternative):
        fields = normal_fields(
            BootstrapWaldTestResult, alternative=alternative
        )
        fields["p_value"] = min(1.0, fields["p_value"] + 0.01)
        fields["reject_null"] = fields["p_value"] < 0.05
        with pytest.raises(ValueError, match="does not follow from z"):
            BootstrapWaldTestResult(**fields)

    @pytest.mark.parametrize("se", [0.0, -0.1, float("inf"), float("nan")])
    def test_standard_error_above_zero(self, se):
        fields = normal_fields(ParametricNullTestResult)
        fields["standard_error"] = se
        with pytest.raises(ValueError, match="standard_error must be"):
            ParametricNullTestResult(**fields)

    def test_p_values_match_scipy(self):
        z = 1.7
        compute = NormalTheoryTestResult.compute_p_value
        assert compute(z, "greater") == pytest.approx(stats.norm.sf(z))
        assert compute(z, "less") == pytest.approx(stats.norm.cdf(z))
        assert compute(z, "two-sided") == pytest.approx(
            2 * stats.norm.sf(z)
        )

    def test_null_reference_is_the_normal_under_h0(self):
        result = make(ParametricNullTestResult, null_mean=-0.002, se=0.05)
        reference = result.null_reference()
        assert reference.mean() == pytest.approx(-0.002)
        assert reference.std() == pytest.approx(0.05)


class TestParametricNullTestResult:

    def test_null_variance_is_se_squared(self):
        assert make(ParametricNullTestResult, se=0.2).null_variance == (
            pytest.approx(0.04)
        )

    @pytest.mark.parametrize("reference", ["", "  ", None])
    def test_reference_required(self, reference):
        fields = normal_fields(ParametricNullTestResult)
        fields["null_variance_reference"] = reference
        with pytest.raises(ValueError, match="must name"):
            ParametricNullTestResult(**fields)

    def test_str_shows_reference_and_null_mean(self):
        text = str(make(ParametricNullTestResult, null_mean=-0.001))
        assert "null variance: Fleiss, Nee & Landis (1979), Eq. 12" in text
        assert "null mean -0.0010" in text

    def test_str_omits_a_zero_null_mean(self):
        assert "null mean" not in str(make(ParametricNullTestResult))


class TestBootstrapWaldTestResult:

    @pytest.mark.parametrize("usable", [1, 4001])
    def test_usable_range(self, usable):
        fields = normal_fields(BootstrapWaldTestResult)
        fields["n_bootstrap_usable"] = usable
        with pytest.raises(ValueError, match="n_bootstrap_usable"):
            BootstrapWaldTestResult(**fields)

    def test_str_names_the_draws_and_normality(self):
        text = str(make(BootstrapWaldTestResult))
        assert "3990 of 4000 bootstrap draws, seed 42" in text
        assert "assumes the estimate is normal" in text

    def test_summary_records_both_counts(self):
        summary = make(BootstrapWaldTestResult).summary()
        assert (
            summary["n_bootstrap_requested"], summary["n_bootstrap_usable"]
        ) == (4000, 3990)


# ============================================================== #
#  Simulated-null results                                        #
# ============================================================== #


class TestSimulatedNullTestResult:

    def test_p_must_follow_from_counts(self):
        fields = simulated_fields(WithinRaterShuffleTestResult)
        fields["n_at_or_above"] += 1
        with pytest.raises(ValueError, match="does not follow from"):
            WithinRaterShuffleTestResult(**fields)

    def test_length_must_match(self):
        fields = simulated_fields(WithinRaterShuffleTestResult)
        fields["n_resamples"] += 1
        with pytest.raises(ValueError, match="draws, but"):
            WithinRaterShuffleTestResult(**fields)

    def test_n_usable_must_match_the_draws(self):
        null = NULL.copy()
        null[:3] = np.nan
        fields = simulated_fields(WithinRaterShuffleTestResult, null=null)
        assert fields["n_usable"] == 997
        WithinRaterShuffleTestResult(**fields)
        fields["n_usable"] = 1000
        with pytest.raises(ValueError, match="defined draws"):
            WithinRaterShuffleTestResult(**fields)

    def test_all_nan_refused(self):
        null = np.full(10, np.nan)
        fields = simulated_fields(UniformGuessTestResult)
        fields.update(
            null_distribution=null, n_resamples=10, n_usable=0,
            n_at_or_above=0, n_at_or_below=0, p_value=1.0,
            reject_null=False,
        )
        with pytest.raises(ValueError, match="at least"):
            UniformGuessTestResult(**fields)

    def test_needs_an_array(self):
        fields = simulated_fields(UniformGuessTestResult)
        fields["null_distribution"] = list(NULL)
        with pytest.raises(TypeError, match="1-D np.ndarray"):
            UniformGuessTestResult(**fields)

    @pytest.mark.parametrize("alternative,expected", [
        ("greater", 0.5), ("less", 0.3), ("two-sided", 0.6),
    ])
    def test_compute_p_value(self, alternative, expected):
        assert SimulatedNullTestResult.compute_p_value(
            4, 2, 9, alternative
        ) == pytest.approx(expected)

    @pytest.mark.parametrize("cls", SIMULATED)
    def test_array_left_out_of_eq_and_repr(self, cls):
        first = make(cls)
        second = cls(**{
            **simulated_fields(cls),
            "null_distribution": NULL.copy(),
        })
        assert first == second
        assert "null_distribution" not in repr(first)

    def test_null_reference_is_the_draws(self):
        result = make(PoolAndRedistributeTestResult)
        assert result.null_reference() is result.null_distribution

    def test_usable_count_printed_only_when_draws_were_lost(self):
        assert "1000 draws, seed 42" in str(make(UniformGuessTestResult))
        null = NULL.copy()
        null[0] = np.nan
        result = UniformGuessTestResult(
            **simulated_fields(UniformGuessTestResult, null=null)
        )
        assert "999 of 1000 draws usable" in str(result)

    def test_two_sided_note(self):
        text = str(make(UniformGuessTestResult, alternative="two-sided"))
        assert "Fisher's rule" in text
        assert "Fisher's rule" not in str(make(UniformGuessTestResult))

    def test_summary_has_null_mean(self):
        summary = make(WithinRaterShuffleTestResult).summary()
        assert summary["null_mean"] == pytest.approx(float(NULL.mean()))


class TestFixedProbabilityGuessTestResult:

    def test_probabilities_printed_and_read_only(self):
        result = make(FixedProbabilityGuessTestResult)
        assert "probabilities: a 0.30, b 0.70" in str(result)
        assert result.summary()["probabilities"] == {"a": 0.3, "b": 0.7}
        with pytest.raises(TypeError):
            result.probabilities["a"] = 0.5

    @pytest.mark.parametrize("probabilities", [
        {"a": 0.3, "b": 0.6}, {"a": 0.0, "b": 1.0}, {}, None,
    ])
    def test_bad_probabilities(self, probabilities):
        fields = simulated_fields(FixedProbabilityGuessTestResult)
        fields["probabilities"] = probabilities
        with pytest.raises(ValueError, match="probabilities must"):
            FixedProbabilityGuessTestResult(**fields)
