"""
HypothesisTestPlotter: what the plot says, not how it looks.

Each test reads the figure back and checks that it states the facts of the
test: H₀, the p-value with what it came from, and that the red draws are
exactly the ones counted toward p.
"""

import matplotlib

matplotlib.use("Agg")  # draw without a screen, as on CI

import matplotlib.pyplot as plt
import numpy as np
import pytest

from interrater.analyzers import FleissKappaAnalyzer
from interrater.analyzers.configs import FleissKappaConfig
from interrater.analyzers.configs.hypothesis_test_configs import (
    HypothesisTestConfig,
)
from interrater.analyzers.hypothesis_testers import HypothesisTester
from interrater.data_objects.ratings import Ratings
from interrater.semantics.categories import UnorderedCategories
from interrater.semantics.ratings_semantics import RatingsSemantics
from interrater.visualizers import HypothesisTestPlotter

from fixtures.through_cleaner import clean_ratings


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


def _ratings(agreement: float) -> Ratings:
    """30 subjects, 3 raters, 3 categories; each copies the truth with this
    probability."""
    rng = np.random.default_rng(42)
    truth = rng.integers(0, 3, 30)
    noise = rng.integers(0, 3, (30, 3))
    codes = np.where(rng.random((30, 3)) < agreement, truth[:, None], noise)
    cats = UnorderedCategories(names=("A", "B", "C"))
    return clean_ratings(
        category_index=codes.astype(np.int8),
        semantics=RatingsSemantics(raters=3, categories=cats),
    )


def _test(tester_method, agreement=0.6, **settings):
    analyzer = FleissKappaAnalyzer(
        _ratings(agreement), FleissKappaConfig(n_resamples=200)
    )
    data = {"tester_method": tester_method, **settings}
    if tester_method not in ("parametric_null", "bootstrap_wald"):
        data.setdefault("n_resamples", 500)
    config = HypothesisTestConfig.build_from_dict(data, "fleiss_kappa")
    return HypothesisTester.build(analyzer, config).run()


def _legend(fig):
    return [t.get_text() for t in fig.axes[0].get_legend().get_texts()]


def _box(fig):
    return " ".join(t.get_text() for t in fig.axes[0].texts)


METHODS = [
    "parametric_null", "bootstrap_wald", "within_rater_shuffle",
    "pool_and_redistribute", "uniform_guess",
]


class TestBuild:

    @pytest.mark.parametrize("method", METHODS)
    def test_every_tester_draws(self, method):
        fig = HypothesisTestPlotter.build_from_result(_test(method)).draw()
        assert isinstance(fig, plt.Figure)

    def test_not_a_result(self):
        with pytest.raises(TypeError, match="HypothesisTestResult"):
            HypothesisTestPlotter.build_from_result("result")

    def test_base_cannot_be_built_directly(self):
        with pytest.raises(TypeError, match="build_from_result"):
            HypothesisTestPlotter(result=_test("uniform_guess"))

    def test_bins_refused_for_a_z_test(self):
        with pytest.raises(ValueError, match="bins applies only"):
            HypothesisTestPlotter.build_from_result(
                _test("parametric_null"), bins=30
            )

    def test_bins_used_for_draws(self):
        result = _test("within_rater_shuffle", agreement=0.0)
        fig = HypothesisTestPlotter.build_from_result(
            result, bins=7
        ).draw()
        # Two stacked histograms of 7 bars each
        assert len(fig.axes[0].patches) == 14

    def test_draws_into_given_axes(self):
        fig, ax = plt.subplots()
        out = HypothesisTestPlotter.build_from_result(
            _test("uniform_guess")
        ).draw(ax=ax)
        assert out is fig


class TestWhatThePlotSays:

    @pytest.mark.parametrize("method", METHODS)
    def test_title_is_h0(self, method):
        result = _test(method)
        fig = HypothesisTestPlotter.build_from_result(result).draw()
        title = fig.axes[0].get_title().replace("\n", " ")
        assert title == result.null_hypothesis

    @pytest.mark.parametrize("method", METHODS)
    def test_box_gives_p_and_decision(self, method):
        result = _test(method, agreement=0.3, alternative="two-sided")
        box = _box(HypothesisTestPlotter.build_from_result(result).draw())
        assert f"two-sided p = {result.p_value:.4f}" in box
        assert "at alpha = 0.05" in box

    def test_tiny_p_is_not_printed_as_zero(self):
        result = _test("parametric_null", alternative="two-sided")
        assert result.p_value < 0.0001
        box = _box(HypothesisTestPlotter.build_from_result(result).draw())
        assert "two-sided p < 0.0001" in box
        assert "p = 0.0000" not in box

    def test_draws_box_shows_the_counts(self):
        result = _test("within_rater_shuffle")
        box = _box(HypothesisTestPlotter.build_from_result(result).draw())
        count = f"{result.n_at_or_above:,}"
        assert f"({count} + 1) / ({result.n_usable:,} + 1)" in box

    def test_z_test_box_shows_z(self):
        result = _test("parametric_null")
        box = _box(HypothesisTestPlotter.build_from_result(result).draw())
        assert f"z = {result.z_statistic:.2f}" in box

    def test_red_draws_are_the_counted_ones(self):
        result = _test("within_rater_shuffle", agreement=0.0)
        fig = HypothesisTestPlotter.build_from_result(result).draw()
        patches = fig.axes[0].patches
        red = sum(
            p.get_height() for p in patches
            if p.get_facecolor()[:3] == matplotlib.colors.to_rgb("firebrick")
        )
        assert red == result.n_at_or_above

    @pytest.mark.parametrize(
        "method", ["within_rater_shuffle", "bootstrap_wald"]
    )
    def test_legend_has_observed_and_null_mean(self, method):
        result = _test(method)
        legend = _legend(
            HypothesisTestPlotter.build_from_result(result).draw()
        )
        assert f"observed {result.point_estimate:.3f}" in legend
        assert any(text.startswith("null mean") for text in legend)

    def test_caption_names_the_tester(self):
        result = _test("pool_and_redistribute")
        fig = HypothesisTestPlotter.build_from_result(result).draw()
        assert "(pool_and_redistribute)" in fig.axes[0].get_xlabel()
