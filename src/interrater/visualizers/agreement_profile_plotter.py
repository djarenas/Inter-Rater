"""Plotter for an AgreementProfile: how categories were used and agreed on."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import matplotlib.pyplot as plt
import numpy as np

from ..intermediates.data_profiles import AgreementProfile

if TYPE_CHECKING:
    from ..data_objects.ratings import Ratings
    from ..intermediates.results import PointEstimateResult

_ERROR_PREFIX = "[AgreementProfilePlotter] Error"

# Written where a bar is missing because its value is NaN
NOT_AVAILABLE = "n/a"

# The legend of draw_specific_agreement, two lines each so the axes keep
# their width
PREVALENCE_LABEL = (
    "prevalence: share of ratings, averaged over subjects\n"
    "(the specific agreement chance alone would give)"
)
SPECIFIC_AGREEMENT_LABEL = (
    "specific agreement: of the ratings in the category,\n"
    "the share the other rater of a pair matched"
)


@dataclass(frozen=True, kw_only=True)
class AgreementProfilePlotter:
    """
    I plot an AgreementProfile, in two views.

    I am built from Ratings or from a coefficient's result, which always
    carries an AgreementProfile. A permutation result carries none.

    Method 1: draw_rater_marginals. Groups bars by category, one bar per
    rater: each rater's share of their ratings in that category. Raters who
    use a category at different rates show as bars of different heights
    side by side.

    For two raters and two categories, the gap between the two bars for the
    first category is the bias index BI of Byrt, Bishop & Carlin (1993,
    p. 424); with more raters or categories it is the same idea, but not
    their index. The plot shows this gap but does not print it; the number
    is AgreementProfile.prevalence_bias.bias_index.

    Method 2: draw_specific_agreement. Shows two bars per category: its
    prevalence (the share of ratings in it, averaged over subjects) and its
    specific agreement (of its ratings, the share the other rater of a pair
    matched). A category nobody used has no specific agreement and is marked
    n/a.

    The prevalence bar is useful as it quantifies chance. If raters applied
    the overall shares p_j to every subject, the null model of Fleiss (1971,
    p. 380), the other rater of a pair would match a rating in category j
    with probability p_j. Therefore, a common category can get high specific
    agreement by chance alone; each category's specific agreement should be
    compared to its prevalence, and not against zero.

    With two raters, specific agreement on the two categories of a 2 x 2
    table is the proportion of positive and of negative agreement, p_pos =
    2a/(N + a - d) and p_neg = 2d/(N - a + d), which Byrt, Bishop & Carlin
    (1993, p. 428) give, after Cicchetti and Feinstein, as a way to resolve
    the paradoxes of high agreement with low kappa.

    References
    ----------
    Byrt, T., Bishop, J., & Carlin, J. B. (1993). Bias, prevalence and
        kappa. Journal of Clinical Epidemiology, 46(5), 423-429.
    Cicchetti, D. V., & Feinstein, A. R. (1990). High agreement but low
        kappa: II. Resolving the paradoxes. Journal of Clinical
        Epidemiology, 43(6), 551-558.
    Fleiss, J. L. (1971). Measuring nominal scale agreement among many
        raters. Psychological Bulletin, 76(5), 378-382.

    Attributes
    ----------
    agreement_profile : AgreementProfile
        The profile to plot.
    """

    # Attribute declarations
    # Populated at this level
    agreement_profile: AgreementProfile

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate my attributes."""
        if not isinstance(self.agreement_profile, AgreementProfile):
            raise TypeError(
                f"{_ERROR_PREFIX}: agreement_profile must be an "
                f"AgreementProfile, got {type(self.agreement_profile).__name__}"
            )

    @classmethod
    def build_from_ratings(cls, ratings: Ratings) -> AgreementProfilePlotter:
        """
        Build me from a Ratings object.

        Parameters
        ----------
        ratings : Ratings
            The ratings whose agreement to plot.

        Returns
        -------
        AgreementProfilePlotter
        """
        return cls(agreement_profile=AgreementProfile.build_from_ratings(ratings))

    @classmethod
    def build_from_result(
        cls, result: PointEstimateResult,
    ) -> AgreementProfilePlotter:
        """
        Build me from a coefficient's result.

        Parameters
        ----------
        result : PointEstimateResult
            Any coefficient's result from ``estimate()``.

        Returns
        -------
        AgreementProfilePlotter

        Raises
        ------
        TypeError
            If result is not a PointEstimateResult. A permutation result
            carries no agreement profile.
        """
        from ..intermediates.results import PointEstimateResult

        if not isinstance(result, PointEstimateResult):
            raise TypeError(
                f"{_ERROR_PREFIX}: result must be a PointEstimateResult, got "
                f"{type(result).__name__}; a permutation result carries no "
                f"agreement profile"
            )
        return cls(agreement_profile=result.agreement_profile)

    # Public API ------------------------------------------------------------- #

    def draw_rater_marginals(self, ax: plt.Axes | None = None) -> plt.Figure:
        """
        Draw each rater's share of their ratings in each category.

        Parameters
        ----------
        ax : plt.Axes | None
            Axes to draw on. If None, a new Figure and Axes are created.

        Returns
        -------
        plt.Figure
            The figure containing the plot.
        """
        profile = self.agreement_profile
        names = profile.category_names
        raters = list(profile.rater_marginals)
        n_categories, n_raters = len(names), len(raters)

        if ax is None:
            width = max(5.0, 0.35 * n_categories * n_raters + 2.5)
            fig, ax = plt.subplots(figsize=(width, 4.5))
        else:
            fig = ax.figure

        # One group per category, one bar per rater, in declared order
        bar_width = 0.8 / n_raters
        positions = np.arange(n_categories)
        for r, rater in enumerate(raters):
            shares = [profile.rater_marginals[rater][c] for c in names]
            x = positions - 0.4 + bar_width * (r + 0.5)
            _bars_or_na(ax, x, shares, bar_width, label=rater, zorder=2)

        ax.set_xlim(-0.6, n_categories - 0.4)
        ax.set_xticks(positions)
        ax.set_xticklabels(names, fontsize=9)
        ax.set_ylim(0, 1.05)
        ax.set_title("How each rater used the categories", fontsize=12)
        ax.set_ylabel("Share of the rater's ratings", fontsize=10)
        ax.set_xlabel(_subjects_label(profile), fontsize=10)
        # Outside the axes: on many raters the legend would cover the bars
        ax.legend(
            fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1.0),
            title="Rater", title_fontsize=8, frameon=False,
        )
        ax.grid(axis="y", alpha=0.3)
        fig.tight_layout()

        return fig

    def draw_specific_agreement(self, ax: plt.Axes | None = None) -> plt.Figure:
        """
        Draw each category's prevalence and specific agreement side by side.

        Parameters
        ----------
        ax : plt.Axes | None
            Axes to draw on. If None, a new Figure and Axes are created.

        Returns
        -------
        plt.Figure
            The figure containing the plot.
        """
        profile = self.agreement_profile
        names = profile.category_names
        n_categories = len(names)

        if ax is None:
            width = max(5.5, 0.9 * n_categories + 2.5)
            fig, ax = plt.subplots(figsize=(width, 5.5))
        else:
            fig = ax.figure

        bar_width = 0.38
        positions = np.arange(n_categories)
        # Each value is written on its bar: a specific agreement of 0 on the
        # rare category is the point of this view, and a zero bar is invisible
        _bars_or_na(
            ax, positions - bar_width / 2,
            [profile.prevalence[c] for c in names], bar_width,
            label=PREVALENCE_LABEL,
            write_values=True,
            color="lightgray", edgecolor="gray", zorder=2,
        )
        _bars_or_na(
            ax, positions + bar_width / 2,
            [profile.specific_agreement[c] for c in names], bar_width,
            label=SPECIFIC_AGREEMENT_LABEL,
            write_values=True,
            color="steelblue", zorder=2,
        )

        ax.set_xlim(-0.6, n_categories - 0.4)
        ax.set_xticks(positions)
        ax.set_xticklabels(names, fontsize=9)
        ax.set_ylim(0, 1.1)
        ax.set_title("How often raters agreed on each category", fontsize=12)
        ax.set_ylabel("Share", fontsize=10)
        ax.set_xlabel(_subjects_label(profile), fontsize=10)
        # Below the axes: two two-line entries would cover the bars
        ax.legend(
            fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.14),
            frameon=False,
        )
        ax.grid(axis="y", alpha=0.3)
        fig.tight_layout()

        return fig


# Private helpers ------------------------------------------------------- #


def _bars_or_na(
    ax, x, values, width, label, write_values: bool = False, **style,
) -> None:
    """
    Bars at x, with n/a written in place of any NaN value, and each value
    written above its bar when asked.
    """
    x = np.asarray(x, dtype=np.float64)
    values = np.asarray(values, dtype=np.float64)
    defined = ~np.isnan(values)
    ax.bar(x[defined], values[defined], width, label=label, **style)
    for xi in x[~defined]:
        ax.text(xi, 0.01, NOT_AVAILABLE, ha="center", va="bottom", fontsize=8)
    if write_values:
        for xi, value in zip(x[defined], values[defined]):
            ax.text(
                xi, value + 0.01, f"{value:.2f}",
                ha="center", va="bottom", fontsize=8,
            )


def _subjects_label(profile: AgreementProfile) -> str:
    """The pool the profile was computed from, for the x-axis label."""
    return (
        f"{profile.n_subjects:,} subjects rated at least twice, "
        f"{profile.n_ratings:,} ratings"
    )
