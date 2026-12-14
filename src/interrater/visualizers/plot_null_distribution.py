"""
Visualization of a permutation test: the null distribution and the observed
value.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import matplotlib.pyplot as plt
import numpy as np

from ..intermediates.results.analyzer_results import result_class_for
from .plot_bootstrap_distribution import _bins_for, _text_box

if TYPE_CHECKING:
    from ..intermediates.results import HypothesisTestResult

_ERROR_PREFIX = "[plot_null_distribution] Error"


def plot_null_distribution(
    result: HypothesisTestResult,
    ax: plt.Axes | None = None,
    bins: int | str = "auto",
) -> plt.Figure:
    """
    Plot a permutation test: what agreement looks like for your data
    and for random chance.

    The histogram is the coefficient on every usable shuffle of the ratings:
    the null distribution. A solid line marks the observed value. The
    shuffles counted toward the p-value are colored: those at or above the
    observed value for 'greater', at or below for 'less', and for
    'two-sided' the smaller of the two tails, since the p-value is twice
    that tail.

    A box gives the p-value with the counts it was computed from, so the
    plot shows the arithmetic and not only its answer:
    (count + 1) / (usable + 1), doubled for two-sided and capped at 1
    (Phipson & Smyth 2010).

    The shuffles come from the scheme in the hypothesis test config
    (within_rater_shuffle or pool_and_redistribute). Both keep every empty
    cell empty: no answer lands on a subject its rater was not shown. So
    the null distribution belongs to your study's design, not to a
    filled-in table. See analyzers/resampling_functions/README.md.

    Parameters
    ----------
    result : HypothesisTestResult
        From ``hypothesis_test()`` with method='permutation'.
    ax : plt.Axes | None
        Axes to draw on. If None, a new Figure and Axes are created.
    bins : int | str
        Passed to ``Axes.hist``. Default 'auto'; with few distinct values,
        each value gets its own bar.

    Returns
    -------
    plt.Figure
        The figure containing the plot.

    Raises
    ------
    TypeError
        If result is not a HypothesisTestResult.
    ValueError
        If the test was parametric_null, which has a formula rather than
        shuffles. A permutation result always records the counts its
        p-value came from, so those are not checked here.

    References
    ----------
    Phipson, B., & Smyth, G. K. (2010). Permutation P-values should never be
        zero: calculating exact P-values when permutations are randomly
        drawn. Statistical Applications in Genetics and Molecular Biology,
        9(1), Article 39.
    """
    from ..intermediates.results import HypothesisTestResult

    if not isinstance(result, HypothesisTestResult):
        raise TypeError(
            f"{_ERROR_PREFIX}: result must be a HypothesisTestResult from "
            f"hypothesis_test(), got {type(result).__name__}"
        )
    if result.method != "permutation":
        raise ValueError(
            f"{_ERROR_PREFIX}: only a permutation test has a null "
            f"distribution to plot. A parametric_null test uses a formula; "
            f"its z and p are in the result."
        )

    # Named as the coefficient's own result class names it
    label = result_class_for(result.coefficient_name).PRINTED_NAME
    draws = np.asarray(result.null_distribution, dtype=float)
    usable = draws[np.isfinite(draws)]

    if ax is None:
        fig, ax = plt.subplots(figsize=(7, 4.5))
    else:
        fig = ax.figure

    # ------------------------------------------------------------------ #
    # Which tail counted toward p
    # ------------------------------------------------------------------ #

    n = result.n_usable
    greater = (result.n_at_or_above + 1) / (n + 1)
    less = (result.n_at_or_below + 1) / (n + 1)

    # Ties within the same tolerance Analyzer._permutation_p_value counts
    # with, so the colored bars add up to the count in the box.
    tol = 100 * np.finfo(float).eps * max(abs(result.point_estimate), 1.0)
    at_or_above = usable >= result.point_estimate - tol
    at_or_below = usable <= result.point_estimate + tol
    if result.alternative == "greater" or (
        result.alternative == "two-sided" and greater <= less
    ):
        tail, side = at_or_above, "above"
    else:
        tail, side = at_or_below, "below"

    # ------------------------------------------------------------------ #
    # Histogram, split into the counted tail and the rest
    # ------------------------------------------------------------------ #

    bins, _ = _bins_for(usable, bins)
    edges = np.histogram_bin_edges(usable, bins=bins)
    ax.hist(
        [usable[~tail], usable[tail]], bins=edges, stacked=True,
        color=["lightgray", "firebrick"], edgecolor="gray", linewidth=0.5,
        label=["shuffles", f"shuffles at or {side} the observed value"],
        zorder=1,
    )
    ax.axvline(result.point_estimate, color="black", linewidth=1.5, zorder=3,
               label=f"observed {result.point_estimate:.3f}")

    # ------------------------------------------------------------------ #
    # The p-value and its arithmetic
    # ------------------------------------------------------------------ #

    count = result.n_at_or_above if side == "above" else result.n_at_or_below
    formula = f"({count:,} + 1) / ({n:,} + 1)"
    if result.alternative == "two-sided":
        formula = f"2 x {formula}"
        if 2 * min(greater, less) > 1:
            formula += ", capped at 1"
    decision = "reject" if result.reject_null else "fail to reject"
    _text_box(
        ax,
        f"{result.alternative} p = {result.p_value:.4f}\n"
        f"  = {formula}\n"
        f"{decision} at alpha = {result.alpha}",
    )

    # ------------------------------------------------------------------ #
    # Labels
    # ------------------------------------------------------------------ #

    caption = f"{n:,} of {result.n_resamples:,} shuffles usable"
    ax.set_title(f"{label}: permutation test", fontsize=12)
    ax.set_xlabel(f"{label}\n{caption}", fontsize=10)
    ax.set_ylabel("Shuffles", fontsize=10)
    ax.set_ylim(top=ax.get_ylim()[1] * 1.45)
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()

    return fig
