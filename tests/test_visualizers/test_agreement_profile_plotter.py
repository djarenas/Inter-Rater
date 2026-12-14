"""
AgreementProfilePlotter: what the plot says, not how it looks.

Each test reads the figure back and checks that it states the facts of the
agreement profile: each rater's share in each category, and each
category's prevalence and specific agreement, with n/a where a value is
undefined. One test checks the docstring's claim that, with two raters,
specific agreement is Cicchetti and Feinstein's p_pos and p_neg.
"""

import matplotlib

matplotlib.use("Agg")  # draw without a screen, as on CI

import matplotlib.pyplot as plt
import numpy as np
import pytest

from interrater import AgreementProfilePlotter
from interrater.analyzers import FleissKappaAnalyzer
from interrater.analyzers.configs import FleissKappaConfig
from interrater.analyzers.configs.cohen_kappa_config import CohenKappaConfig
from interrater.analyzers.configs.pairwise_permutation_config import (
    PairwisePermutationConfig,
)
from interrater.analyzers.permutation_analysis import PairwisePermutationAnalysis
from interrater.intermediates.data_profiles import AgreementProfile
from interrater.semantics.categories import UnorderedCategories
from interrater.semantics.ratings_semantics import RatingsSemantics
from interrater.visualizers.agreement_profile_plotter import (
    NOT_AVAILABLE,
    PREVALENCE_LABEL,
    SPECIFIC_AGREEMENT_LABEL,
)

from fixtures.through_cleaner import clean_ratings

RATERS = ("ann", "bob", "cat")
CATEGORIES = ("A", "B", "C")


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


@pytest.fixture
def three_raters():
    """30 subjects, 3 raters, 3 categories, every subject rated by all."""
    rng = np.random.default_rng(42)
    codes = rng.integers(0, 3, (30, 3)).astype(np.int8)
    semantics = RatingsSemantics(
        raters=list(RATERS), categories=UnorderedCategories(CATEGORIES)
    )
    return clean_ratings(codes, semantics)


def _two_by_two(a, b, c, d, categories=("yes", "no")):
    """
    Two raters on a 2 x 2 table, as Byrt, Bishop & Carlin lay it out:
    a both yes, d both no, b only rater B yes, c only rater A yes.
    """
    rows = [[0, 0]] * a + [[1, 0]] * b + [[0, 1]] * c + [[1, 1]] * d
    semantics = RatingsSemantics(
        raters=["A", "B"], categories=UnorderedCategories(categories)
    )
    return clean_ratings(np.array(rows, dtype=np.int8), semantics)


def _heights(fig, label):
    """Bar heights of the series with this legend label, in drawn order."""
    (container,) = [c for c in fig.axes[0].containers if c.get_label() == label]
    return [bar.get_height() for bar in container]


def _texts(fig):
    return [t.get_text() for t in fig.axes[0].texts]


# -- Construction ------------------------------------------------------------ #


class TestConstruction:

    def test_from_ratings(self, three_raters):
        plotter = AgreementProfilePlotter.build_from_ratings(three_raters)
        assert plotter.agreement_profile.category_names == CATEGORIES

    def test_from_point_estimate_result(self, three_raters):
        result = FleissKappaAnalyzer(
            three_raters, FleissKappaConfig(n_resamples=20, random_state=42),
        ).estimate()
        plotter = AgreementProfilePlotter.build_from_result(result)
        assert plotter.agreement_profile is result.agreement_profile

    def test_permutation_result_refused(self, three_raters):
        config = PairwisePermutationConfig(
            coefficient_to_compute="cohen_kappa",
            config_of_coefficient=CohenKappaConfig(n_resamples=20, random_state=42),
        )
        result = PairwisePermutationAnalysis(three_raters, config).run()
        with pytest.raises(TypeError, match="carries no agreement profile"):
            AgreementProfilePlotter.build_from_result(result)

    def test_not_an_agreement_profile_refused(self, three_raters):
        with pytest.raises(TypeError, match="must be an AgreementProfile"):
            AgreementProfilePlotter(agreement_profile=three_raters)


# -- draw_rater_marginals ---------------------------------------------------- #


class TestDrawRaterMarginals:

    def test_returns_figure_and_uses_given_axes(self, three_raters):
        fig, ax = plt.subplots()
        plotter = AgreementProfilePlotter.build_from_ratings(three_raters)
        assert plotter.draw_rater_marginals(ax=ax) is fig

    def test_categories_on_the_x_axis(self, three_raters):
        fig = AgreementProfilePlotter.build_from_ratings(
            three_raters
        ).draw_rater_marginals()
        labels = [t.get_text() for t in fig.axes[0].get_xticklabels()]
        assert labels == list(CATEGORIES)

    def test_one_series_per_rater_with_their_shares(self, three_raters):
        """Each rater's bars are their shares, in declared category order."""
        profile = AgreementProfile.build_from_ratings(three_raters)
        fig = AgreementProfilePlotter(agreement_profile=profile).draw_rater_marginals()
        for rater in RATERS:
            expected = [profile.rater_marginals[rater][c] for c in CATEGORIES]
            assert _heights(fig, rater) == pytest.approx(expected)

    def test_legend_names_the_raters(self, three_raters):
        fig = AgreementProfilePlotter.build_from_ratings(
            three_raters
        ).draw_rater_marginals()
        legend = fig.axes[0].get_legend()
        assert [t.get_text() for t in legend.get_texts()] == list(RATERS)


# -- draw_specific_agreement ------------------------------------------------- #


class TestDrawSpecificAgreement:

    def test_returns_figure_and_uses_given_axes(self, three_raters):
        fig, ax = plt.subplots()
        plotter = AgreementProfilePlotter.build_from_ratings(three_raters)
        assert plotter.draw_specific_agreement(ax=ax) is fig

    def test_bars_are_the_profile_values(self, three_raters):
        profile = AgreementProfile.build_from_ratings(three_raters)
        fig = AgreementProfilePlotter(agreement_profile=profile).draw_specific_agreement()
        assert _heights(fig, PREVALENCE_LABEL) == pytest.approx(
            [profile.prevalence[c] for c in CATEGORIES]
        )
        assert _heights(fig, SPECIFIC_AGREEMENT_LABEL) == pytest.approx(
            [profile.specific_agreement[c] for c in CATEGORIES]
        )

    def test_values_are_written_including_zero(self):
        """
        Byrt, Bishop & Carlin's Table 9: 90% agreement, no subject both
        raters called 'no'. Specific agreement on 'no' is 0, a bar of no
        height, so its value must be written.
        """
        fig = AgreementProfilePlotter.build_from_ratings(
            _two_by_two(a=90, b=5, c=5, d=0)
        ).draw_specific_agreement()
        assert "0.00" in _texts(fig)

    def test_unused_category_is_n_a_not_a_bar(self):
        """A category nobody used has no specific agreement: n/a, no bar."""
        ratings = _two_by_two(
            a=10, b=2, c=3, d=5, categories=("yes", "no", "unused")
        )
        fig = AgreementProfilePlotter.build_from_ratings(
            ratings
        ).draw_specific_agreement()
        assert len(_heights(fig, SPECIFIC_AGREEMENT_LABEL)) == 2
        assert NOT_AVAILABLE in _texts(fig)

    @pytest.mark.parametrize("a, b, c, d", [(40, 9, 6, 45), (90, 5, 5, 0)])
    def test_two_raters_give_p_pos_and_p_neg(self, a, b, c, d):
        """
        The docstring's claim: with two raters, specific agreement is
        p_pos = 2a/(N + a - d) and p_neg = 2d/(N - a + d), Byrt, Bishop &
        Carlin (1993, p. 428). The first table is their Table 1.
        """
        n = a + b + c + d
        fig = AgreementProfilePlotter.build_from_ratings(
            _two_by_two(a, b, c, d)
        ).draw_specific_agreement()
        assert _heights(fig, SPECIFIC_AGREEMENT_LABEL) == pytest.approx(
            [2 * a / (n + a - d), 2 * d / (n - a + d)]
        )
