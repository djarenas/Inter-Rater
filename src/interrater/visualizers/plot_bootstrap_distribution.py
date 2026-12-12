"""
Visualization of one coefficient's bootstrap distribution and its interval.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import matplotlib.pyplot as plt
import numpy as np

if TYPE_CHECKING:
    from ..intermediates.results import PointEstimateResult

_ERROR_PREFIX = "[plot_bootstrap_distribution] Error"

# Display names for the interval methods
_METHOD_NAMES = {"bca": "BCa", "percentile": "percentile"}

# Up to this many distinct values, the draws get one bar per value.
_MAX_DISCRETE_VALUES = 60


def plot_bootstrap_distribution(
    result: PointEstimateResult,
    ax: plt.Axes | None = None,
    bins: int | str = "auto",
) -> plt.Figure:
    """
    Plot a coefficient's bootstrap distribution with its interval.

    The histogram is the usable draws; draws whose coefficient was undefined
    are left out and counted in the caption, as the interval counted them.
    A solid line marks the point estimate and the shaded band the interval,
    labeled with the method that actually produced it: a BCa that fell
    back says 'percentile', because it is one.

    When the interval is BCa, also shows what BCa did. The plain percentile
    interval from the same draws is drawn as a dashed outline, so the shift
    BCa made is visible, and a box gives its two corrections in words:

    - z0, the bias correction: whether the draws sit centered on the point
      estimate. It is read from the share of draws below the point; 0 means
      half, positive means more than half, so the interval moves up.
    - a, the acceleration: one sixth of the skewness of the
      leave-one-subject-out values (Efron & Tibshirani 1986). It says
      whether the coefficient's spread changes with the coefficient;
      positive leans the interval toward higher values, negative toward
      lower.

    The caption gives how many draws were usable out of the resamples
    asked for.

    Parameters
    ----------
    result : PointEstimateResult
        A coefficient's result from ``estimate()``, with a bootstrap
        interval (ci_method 'percentile' or 'bca').
    ax : plt.Axes | None
        Axes to draw on. If None, a new Figure and Axes are created.
    bins : int | str
        Passed to ``Axes.hist``. Default 'auto'.

    Returns
    -------
    plt.Figure
        The figure containing the plot.

    Raises
    ------
    TypeError
        If result is not a PointEstimateResult.
    ValueError
        If the result has no bootstrap draws to plot: a parametric_null
        interval has none, draws not kept (keep_draws: false) are gone, and
        an interval where every draw failed has nothing to show.

    References
    ----------
    Efron, B., & Tibshirani, R. (1986). Bootstrap methods for standard
        errors, confidence intervals, and other measures of statistical
        accuracy. Statistical Science, 1(1), 54-77.
    """
    from ..intermediates.results import PointEstimateResult
    from ..intermediates.results.ci_results import BootstrapCIResult

    if not isinstance(result, PointEstimateResult):
        raise TypeError(
            f"{_ERROR_PREFIX}: result must be a coefficient's result from "
            f"estimate(), got {type(result).__name__}"
        )

    from ..intermediates.not_computed import NotComputed

    ci = result.confidence_interval
    if not isinstance(ci, BootstrapCIResult):
        raise ValueError(
            f"{_ERROR_PREFIX}: this result has no bootstrap distribution. "
            f"A parametric_null interval is computed from a formula, not "
            f"from draws; use ci_method='percentile' or 'bca' to get one."
        )
    if isinstance(ci.draws, NotComputed):
        raise ValueError(
            f"{_ERROR_PREFIX}: this result's bootstrap draws were not kept "
            f"({ci.draws.reason}). Rerun with keep_draws: true to plot them."
        )

    draws = np.asarray(ci.draws, dtype=float)
    usable = draws[np.isfinite(draws)]
    if usable.size == 0:
        raise ValueError(
            f"{_ERROR_PREFIX}: every one of the {draws.size} bootstrap draws "
            f"was undefined, so there is no distribution to plot."
        )

    # The result names itself; a bare PointEstimateResult has no name
    name = result.PRINTED_NAME or type(result).__name__

    if ax is None:
        fig, ax = plt.subplots(figsize=(7, 4.5))
    else:
        fig = ax.figure

    # ------------------------------------------------------------------ #
    # Draws, point, interval
    # ------------------------------------------------------------------ #

    bins, discrete = _bins_for(usable, bins)
    distinct = _distinct(usable)

    ax.hist(usable, bins=bins, color="lightgray", edgecolor="gray",
            linewidth=0.5, zorder=1)

    level = f"{ci.confidence_level:.0%}"
    if ci.method_used is not None:
        ax.axvspan(
            ci.lower, ci.upper, alpha=0.15, color="steelblue", zorder=0,
            label=f"{level} {_METHOD_NAMES[ci.method_used]} interval "
                  f"[{ci.lower:.3f}, {ci.upper:.3f}]",
        )

    ax.axvline(result.point_estimate, color="black", linewidth=1.5, zorder=3,
               label=f"point estimate {result.point_estimate:.3f}")

    if ci.method_used == "bca":
        _draw_bca_view(ax, usable, ci)
    elif ci.method_intended == "bca":
        # Asked for BCa, got percentile: say so where the corrections would be.
        _text_box(ax, "BCa could not be applied;\nthis is the percentile interval.")

    # ------------------------------------------------------------------ #
    # Labels
    # ------------------------------------------------------------------ #

    caption = f"{ci.n_usable:,} of {ci.n_resamples:,} draws usable"
    if ci.below_recommended_resamples:
        caption += (
            f"; below the {ci.recommended_resamples:,} recommended "
            f"for {_METHOD_NAMES[ci.method_used]}"
        )
    if discrete:
        at_point = float(np.mean(np.round(usable, 10) == round(result.point_estimate, 10)))
        caption += (
            f"\n{distinct.size} distinct values; {at_point:.1%} of draws "
            f"equal the point estimate"
        )

    ax.set_title(f"{name}: bootstrap distribution", fontsize=12)
    ax.set_xlabel(f"{name}\n{caption}", fontsize=10)
    ax.set_ylabel("Draws", fontsize=10)
    # Headroom, so the legend and the BCa box sit above the bars.
    ax.set_ylim(top=ax.get_ylim()[1] * 1.45)
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()

    return fig


# Private helpers ------------------------------------------------------- #


def _distinct(values: np.ndarray) -> np.ndarray:
    """
    The distinct values, treating floats equal to 10 decimals as one.

    The same coefficient reached through different tables can differ in the
    last bit: on 2,000 shuffles of one of the example datasets, 105
    'distinct' Fleiss values were 51 real ones.
    """
    return np.unique(np.round(values, 10))


def _bins_for(values: np.ndarray, bins: int | str) -> tuple:
    """
    Histogram bins, and whether the values were treated as discrete.

    A coefficient on small data takes few distinct values (Brennan-Prediger
    depends only on raw agreement), and automatic bins then leave
    empty gaps between them. With bins='auto' and few distinct values, each
    value gets its own bar instead. Shared with plot_null_distribution.
    """
    distinct = _distinct(values)
    if not (isinstance(bins, str) and bins == "auto"
            and 1 < distinct.size <= _MAX_DISCRETE_VALUES):
        return bins, False
    half_gap = np.min(np.diff(distinct)) / 2
    edges = np.concatenate((
        [distinct[0] - half_gap],
        (distinct[:-1] + distinct[1:]) / 2,
        [distinct[-1] + half_gap],
    ))
    return edges, True


def _draw_bca_view(ax: plt.Axes, usable: np.ndarray, ci) -> None:
    """The percentile interval for comparison; BCa's corrections in words."""
    alpha = ci.alpha
    p_lower = float(np.percentile(usable, (alpha / 2) * 100))
    p_upper = float(np.percentile(usable, (1 - alpha / 2) * 100))
    for x in (p_lower, p_upper):
        ax.axvline(x, color="steelblue", linestyle="--", linewidth=1.0, zorder=2)
    # One legend entry for the pair of dashed lines.
    ax.plot([], [], color="steelblue", linestyle="--", linewidth=1.0,
            label=f"percentile interval, for comparison "
                  f"[{p_lower:.3f}, {p_upper:.3f}]")

    from scipy.stats import norm

    z0 = ci.bias_correction
    a = ci.acceleration
    share_below = float(norm.cdf(z0))
    if abs(a) < 1e-3:
        lean = "no lean"
    elif a > 0:
        lean = "leans toward higher values"
    else:
        lean = "leans toward lower values"
    _text_box(
        ax,
        f"BCa corrections\n"
        f"z0 = {z0:+.3f}  ({share_below:.0%} of draws below the point)\n"
        f"a  = {a:+.4f}  ({lean})",
    )


def _text_box(ax: plt.Axes, text: str) -> None:
    """A boxed note in the top right corner of the axes."""
    ax.text(
        0.98, 0.97, text, transform=ax.transAxes, ha="right", va="top",
        fontsize=8, family="monospace",
        bbox=dict(boxstyle="round", facecolor="white", edgecolor="gray", alpha=0.9),
        zorder=4,
    )
