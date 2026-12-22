"""Plotter for a hypothesis test: the null under H₀ and the observed value."""

from __future__ import annotations

import textwrap
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, ClassVar

import matplotlib.pyplot as plt
import numpy as np

from ..intermediates.results.analyzer_results import result_class_for
from ..intermediates.results.hypothesis_test_results import (
    HypothesisTestResult,
    NormalTheoryTestResult,
    SimulatedNullTestResult,
)
from .plot_bootstrap_distribution import _bins_for, _text_box

if TYPE_CHECKING:
    from scipy.stats._distn_infrastructure import rv_continuous_frozen

_ERROR_PREFIX = "[HypothesisTestPlotter] Error"


@dataclass(frozen=True, kw_only=True)
class HypothesisTestPlotter:
    """
    I plot any hypothesis test result: the null distribution, the observed
    value, the shaded tail that gives p, and the null mean.

    Build me with ``build_from_result``, which picks the drawing for the
    result's branch: a histogram of the draws, or the normal curve of a
    z-test.

    Attributes
    ----------
    result : HypothesisTestResult
        The test to plot.
    """

    # The result branch a private subclass draws
    _RESULT_BRANCH: ClassVar[type]

    # Attribute declarations
    # Populated at this level
    result: HypothesisTestResult

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Refuse the base class and a result of another branch."""
        if type(self) is HypothesisTestPlotter:
            raise TypeError(
                f"{_ERROR_PREFIX}: build me with "
                f"HypothesisTestPlotter.build_from_result(result)."
            )
        if not isinstance(self.result, self._RESULT_BRANCH):
            raise TypeError(
                f"{_ERROR_PREFIX}: result must be a "
                f"{self._RESULT_BRANCH.__name__}, "
                f"got {type(self.result).__name__}."
            )

    @classmethod
    def build_from_result(
        cls, result: HypothesisTestResult, *, bins: int | str = "auto"
    ) -> HypothesisTestPlotter:
        """
        Build the plotter for ``result``.

        Parameters
        ----------
        result : HypothesisTestResult
            From ``hypothesis_test()``.
        bins : int | str, default "auto"
            Histogram bins, for a test that draws its null. With "auto" and
            few distinct values, each value gets its own bar.

        Raises
        ------
        TypeError
            If result is not a HypothesisTestResult.
        ValueError
            If bins is given for a z-test, which has no histogram.
        """
        if isinstance(result, SimulatedNullTestResult):
            return _SimulatedNullPlotter(result=result, bins=bins)
        if isinstance(result, NormalTheoryTestResult):
            if not (isinstance(bins, str) and bins == "auto"):
                raise ValueError(
                    f"{_ERROR_PREFIX}: bins applies only to a test that "
                    f"draws its null; tester_method: "
                    f"{result.TESTER_METHOD} draws a normal curve."
                )
            return _NormalTheoryPlotter(result=result)
        raise TypeError(
            f"{_ERROR_PREFIX}: result must be a HypothesisTestResult from "
            f"hypothesis_test(), got {type(result).__name__}."
        )

    # Public API ------------------------------------------------------------- #

    def draw(self, ax: plt.Axes | None = None) -> plt.Figure:
        """
        Draw the test.

        Parameters
        ----------
        ax : plt.Axes | None
            Axes to draw on. If None, a new Figure and Axes are created.

        Returns
        -------
        plt.Figure
        """
        result = self.result
        if ax is None:
            fig, ax = plt.subplots(figsize=(7, 4.5))
        else:
            fig = ax.figure

        self._draw_null(ax)
        ax.axvline(
            result.point_estimate, color="black", linewidth=1.5, zorder=3,
            label=f"observed {result.point_estimate:.3f}",
        )
        center = self._null_center()
        ax.axvline(
            center, color="gray", linestyle="--", linewidth=1, zorder=3,
            label=f"null mean {center:.3f}",
        )
        decision = "reject" if result.reject_null else "fail to reject"
        if result.p_value < 0.0001:
            p_text = f"{result.alternative} p < 0.0001"
        else:
            p_text = f"{result.alternative} p = {result.p_value:.4f}"
        _text_box(
            ax,
            f"{p_text}\n"
            f"{self._p_arithmetic()}\n"
            f"{decision} at alpha = {result.alpha}",
        )

        label = result_class_for(result.coefficient_name).PRINTED_NAME
        ax.set_title(textwrap.fill(result.null_hypothesis, 60), fontsize=11)
        ax.set_xlabel(f"{label}\n{self._caption()}", fontsize=10)
        ax.set_ylim(top=ax.get_ylim()[1] * 1.45)
        ax.legend(fontsize=8, loc="upper left")
        ax.grid(axis="y", alpha=0.3)
        fig.tight_layout()
        return fig

    # Private helpers -------------------------------------------------------- #

    def _draw_null(self, ax: plt.Axes) -> None:
        raise NotImplementedError

    def _null_center(self) -> float:
        raise NotImplementedError

    def _p_arithmetic(self) -> str:
        raise NotImplementedError

    def _caption(self) -> str:
        raise NotImplementedError


@dataclass(frozen=True, kw_only=True)
class _SimulatedNullPlotter(HypothesisTestPlotter):
    """I draw the draws as a histogram, the counted tail in red."""

    _RESULT_BRANCH: ClassVar[type] = SimulatedNullTestResult

    # Attribute declarations
    # Inherited from parent class HypothesisTestPlotter
    result: SimulatedNullTestResult
    # Populated at this level
    bins: int | str = field(default="auto")

    def _usable(self) -> np.ndarray:
        draws = np.asarray(self.result.null_distribution, dtype=float)
        return draws[np.isfinite(draws)]

    def _tail(self) -> tuple[np.ndarray, str]:
        """The usable draws counted toward p, and which side they are on."""
        result = self.result
        usable = self._usable()
        n = result.n_usable
        greater = (result.n_at_or_above + 1) / (n + 1)
        less = (result.n_at_or_below + 1) / (n + 1)
        # The tester's tie tolerance, so the red bars add up to the count
        tol = 100 * np.finfo(float).eps * max(abs(result.point_estimate), 1.0)
        if result.alternative == "greater" or (
            result.alternative == "two-sided" and greater <= less
        ):
            return usable >= result.point_estimate - tol, "above"
        return usable <= result.point_estimate + tol, "below"

    def _draw_null(self, ax: plt.Axes) -> None:
        usable = self._usable()
        tail, side = self._tail()
        bins, _ = _bins_for(usable, self.bins)
        edges = np.histogram_bin_edges(usable, bins=bins)
        ax.hist(
            [usable[~tail], usable[tail]], bins=edges, stacked=True,
            color=["lightgray", "firebrick"], edgecolor="gray",
            linewidth=0.5,
            label=["draws", f"draws at or {side} the observed value"],
            zorder=1,
        )
        ax.set_ylabel("Draws", fontsize=10)

    def _null_center(self) -> float:
        return float(np.mean(self._usable()))

    def _p_arithmetic(self) -> str:
        result = self.result
        _, side = self._tail()
        count = (
            result.n_at_or_above if side == "above" else result.n_at_or_below
        )
        formula = f"({count:,} + 1) / ({result.n_usable:,} + 1)"
        if result.alternative == "two-sided":
            formula = f"2 x {formula}"
            if result.p_value == 1.0:
                formula += ", capped at 1"
        return f"  = {formula}"

    def _caption(self) -> str:
        result = self.result
        return (
            f"{result.n_usable:,} of {result.n_resamples:,} draws usable "
            f"({result.TESTER_METHOD})"
        )


@dataclass(frozen=True, kw_only=True)
class _NormalTheoryPlotter(HypothesisTestPlotter):
    """I draw the normal under H₀ as a curve, the tail beyond p in red."""

    _RESULT_BRANCH: ClassVar[type] = NormalTheoryTestResult

    # Attribute declarations
    # Inherited from parent class HypothesisTestPlotter
    result: NormalTheoryTestResult

    def _draw_null(self, ax: plt.Axes) -> None:
        result = self.result
        null: rv_continuous_frozen = result.null_reference()
        low = min(null.ppf(0.0005), result.point_estimate)
        high = max(null.ppf(0.9995), result.point_estimate)
        pad = 0.05 * (high - low)
        x = np.linspace(low - pad, high + pad, 400)
        y = null.pdf(x)
        ax.plot(x, y, color="dimgray", linewidth=1.2, zorder=1,
                label="normal under H₀")

        point, mean = result.point_estimate, result.null_mean
        if result.alternative == "greater":
            tail = x >= point
        elif result.alternative == "less":
            tail = x <= point
        else:
            tail = np.abs(x - mean) >= abs(point - mean)
        ax.fill_between(
            x, 0, y, where=tail, color="firebrick", alpha=0.6, zorder=2,
            label="tail beyond the observed value",
        )
        ax.set_ylim(bottom=0)
        ax.set_ylabel("Density", fontsize=10)

    def _null_center(self) -> float:
        return float(self.result.null_mean)

    def _p_arithmetic(self) -> str:
        return f"  z = {self.result.z_statistic:.2f}"

    def _caption(self) -> str:
        result = self.result
        return (
            f"normal under H₀: mean {result.null_mean:.4f}, SD "
            f"{result.standard_error:.4f} ({result.TESTER_METHOD})"
        )
