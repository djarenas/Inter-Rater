"""Result for subset permutation analysis."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ...not_computed import NotComputed
from ..ci_results import BootstrapCIResult
from ..analyzer_results import result_class_for
from .permutation_result import PermutationResult

if TYPE_CHECKING:
    from ...data_profiles.balance_profile import BalanceProfile
    from ...data_profiles.rater_profile import RaterProfile
    from ..analyzer_results.point_estimate_result import PointEstimateResult

_ERROR_PREFIX = "[SubsetPermutationResult] Error"


@dataclass(frozen=True, kw_only=True)
class SubsetPermutationResult(PermutationResult):
    """
    I am the result of computing a coefficient on every C(n_raters, k) subset.

    My parent is PermutationResult. I inherit coefficient_name from
    PermutationResult, and balance_profile, rater_profile, ci_method,
    weights_type, weight_matrix and random_state from PanelResult.

    I hold two kinds of statistics, and the field names make them unmistakable:

    **Each subset (rater heterogeneity):**
    subset_results holds, for every subset, the coefficient's own result
    (a subset of Fleiss' kappa is a FleissKappaResult, with its point
    estimate, interval, draws, parts and profiles, printed and checked like
    any single run) or NotComputed saying why the subset has none. They
    answer "how does agreement scale with panel size, and which subgroups
    agree more or less?"

    - subset_results: each subset's result, or NotComputed
    - n_subsets: C(n_raters, k)
    - subset_k: the size of each subset
    - mean_over_subsets: the mean of the subsets' defined point estimates

    **The mean's bootstrap (over draws, sampling uncertainty):**
    Fields prefixed with ``bootstrap_``. Each subset's own interval and
    draws are in its result; these are the mean's. They answer "how stable
    is the mean?"

    Two bootstrap procedures are supported, recorded in
    ``bootstrap_mean_method``:

    - "correlated": resample subjects once per draw, compute all C(n_raters, k)
      subset coefficients on the same resampled subjects, then average.
      Preserves the correlation structure between subsets sharing raters.
    - "independent": bootstrap each subset separately. Per-subset CIs and
      distributions are the same as correlated (resampling subjects within
      a subset), but the mean is computed across independently-drawn subset
      values, breaking the within-draw correlations.

    The per-subset bootstrap is the same regardless of method: resampling
    subjects within a subset. The method only affects how per-subset draws
    are combined into the mean.

    Fields:

    - bootstrap_mean_method: "correlated" or "independent"
    - bootstrap_ci_of_mean: CI on the mean

    Observed spread and bootstrap width answer different questions with
    different remedies. High spread across subsets means agreement depends
    on which raters are in the panel; maybe some raters need calibration.
    Wide bootstrap CIs means not enough subjects to pin the numbers down;
    maybe collect more data.

    Subsets are tuples of rater indices (0-based, sorted). The raters' names
    are in rater_profile.rater_names.

    Attributes
    ----------
    coefficient_name : str
        Which coefficient was computed, by the name a config uses, e.g.
        "cohen_kappa" (from PermutationResult).
    balance_profile : BalanceProfile
        How many ratings each subject has (from PanelResult). For me:
        the full panel's, before it is split into subsets.
    rater_profile : RaterProfile
        Who the raters are, how much each rated, how much each pair
        overlapped (from PanelResult). For me: subsets are keyed by
        positions into its rater_names.
    ci_method : str
        The interval method (from PanelResult). For me: "percentile" or
        "bca", for every subset and for the mean.
    weights_type : str
        The weighting: "identity" (unweighted), "linear", "quadratic" or
        "custom" (from PanelResult). For me: every subset was computed
        with it, and the mean is weighted the same way.
    weight_matrix : list[list[float]] | None
        The weight matrix that was used, as nested lists; None exactly
        when weights_type is "identity" (from PanelResult).
    random_state : int | None
        The seed the analysis was run with; None exactly when my
        interval is parametric, which uses no random numbers (from
        PanelResult). For me: never None, since every subset is
        bootstrapped; each subset's stream is spawned from it.
    subset_results : dict[tuple[int, ...], PointEstimateResult | NotComputed]
        Each subset's result, computed on the subjects at least two of its
        raters rated: its balance profile says how many, since a subset
        resting on 756 subjects and one resting on 966 are not measuring
        the same study. Its draws are NotComputed when the analysis ran with
        keep_draws false. A subset with fewer than 2 such subjects, or with
        a rater who rated none of them, holds NotComputed instead, saying
        which. A subset whose coefficient is undefined (all ratings in one
        category) has a result with a NaN point estimate.
    n_subsets : int
        Number of subsets: C(n_raters, k).
    subset_k : int
        The size of each subset. Must be >= 2.
    mean_over_subsets : float
        Mean of the subsets' defined point estimates. Checked against them.
    bootstrap_mean_method : str | None
        Which procedure produced the mean-level bootstrap:
        "correlated" (same resampled subjects across all subsets in each
        draw, preserving subset correlations) or "independent" (each subset
        bootstrapped separately). None if no bootstrap of the mean was
        requested.
    bootstrap_ci_of_mean : BootstrapCIResult | None
        Bootstrap CI on the mean, carrying which method ran and how many
        draws failed. None means no bootstrap of the mean was requested,
        which is a different statement from an interval whose
        ``method_used`` is None: that one was attempted and every draw
        failed.
    """

    # Attribute declarations

    # Inherited from parent class PanelResult
    balance_profile: BalanceProfile
    rater_profile: RaterProfile
    ci_method: str
    weights_type: str
    weight_matrix: list[list[float]] | None
    random_state: int | None

    # Inherited from parent class PermutationResult
    coefficient_name: str

    # Each subset (rater heterogeneity)
    subset_results: dict[tuple[int, ...], PointEstimateResult | NotComputed]
    n_subsets: int
    subset_k: int
    mean_over_subsets: float

    # Bootstrap (sampling uncertainty)
    bootstrap_mean_method: str | None
    bootstrap_ci_of_mean: BootstrapCIResult | None

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate subset permutation result attributes."""

        # My parents' checks first, so mine can rely on what they checked
        try:
            super().__post_init__()
        except (ValueError, TypeError) as exc:
            raise type(exc)(f"{_ERROR_PREFIX}: {exc}") from exc

        # --- Each subset ----------------------------------------------------- #

        # Validate subset_k first (needed by key validation below)
        # bool is a subclass of int in Python (PEP 285), so True would pass as 1
        if isinstance(self.subset_k, bool) or not isinstance(
            self.subset_k, (int, np.integer)
        ):
            raise TypeError(
                f"{_ERROR_PREFIX}: subset_k must be int, "
                f"got {type(self.subset_k).__name__}"
            )
        if self.subset_k < 2:
            raise ValueError(
                f"{_ERROR_PREFIX}: subset_k must be >= 2, "
                f"got {self.subset_k}"
            )

        # Validate n_subsets
        # bool is a subclass of int in Python (PEP 285), so True would pass as 1
        if isinstance(self.n_subsets, bool) or not isinstance(
            self.n_subsets, (int, np.integer)
        ):
            raise TypeError(
                f"{_ERROR_PREFIX}: n_subsets must be int, "
                f"got {type(self.n_subsets).__name__}"
            )
        if self.n_subsets < 1:
            raise ValueError(
                f"{_ERROR_PREFIX}: n_subsets must be >= 1, "
                f"got {self.n_subsets}"
            )

        # Validate mean_over_subsets
        # bool is a subclass of int in Python (PEP 285), so True would pass as 1
        if isinstance(self.mean_over_subsets, bool) or not isinstance(
            self.mean_over_subsets, (int, float, np.integer, np.floating)
        ):
            raise TypeError(
                f"{_ERROR_PREFIX}: mean_over_subsets must be float, "
                f"got {type(self.mean_over_subsets).__name__}"
            )

        # Each subset is its coefficient's result or NotComputed, and the
        # mean is the mean of their defined point estimates
        try:
            self._check_unit_results(
                self.subset_results, self.subset_k, self.n_subsets,
                self.mean_over_subsets, "subset",
            )
        except (ValueError, TypeError) as exc:
            raise type(exc)(f"{_ERROR_PREFIX}: {exc}") from exc

        # --- Bootstrap ------------------------------------------------------- #

        # Validate bootstrap_mean_method
        if self.bootstrap_mean_method is not None:
            if not isinstance(self.bootstrap_mean_method, str):
                raise TypeError(
                    f"{_ERROR_PREFIX}: bootstrap_mean_method must be str "
                    f"or None, got "
                    f"{type(self.bootstrap_mean_method).__name__}"
                )
            if self.bootstrap_mean_method not in {
                "correlated",
                "independent",
            }:
                raise ValueError(
                    f"{_ERROR_PREFIX}: bootstrap_mean_method must be "
                    f"'correlated' or 'independent', "
                    f"got '{self.bootstrap_mean_method}'"
                )

        # Cross-validate: mean bootstrap fields require bootstrap_mean_method
        has_mean_bootstrap = (
            self.bootstrap_ci_of_mean is not None
        )
        if has_mean_bootstrap and self.bootstrap_mean_method is None:
            raise ValueError(
                f"{_ERROR_PREFIX}: bootstrap_mean_method must be set "
                f"when mean bootstrap fields are populated"
            )
        if not has_mean_bootstrap and self.bootstrap_mean_method is not None:
            raise ValueError(
                f"{_ERROR_PREFIX}: bootstrap_mean_method is set but "
                f"no mean bootstrap fields are populated"
            )

        # Validate bootstrap_ci_of_mean. An interval validates its own
        # bounds, level, counts, and method at construction, so what is
        # left to check here is that it is one and that it was asked for
        # my ci_method.
        if self.bootstrap_ci_of_mean is not None:
            if not isinstance(self.bootstrap_ci_of_mean, BootstrapCIResult):
                raise TypeError(
                    f"{_ERROR_PREFIX}: bootstrap_ci_of_mean must be "
                    f"BootstrapCIResult or None, got "
                    f"{type(self.bootstrap_ci_of_mean).__name__}"
                )
            if self.bootstrap_ci_of_mean.method_intended != self.ci_method:
                raise ValueError(
                    f"{_ERROR_PREFIX}: bootstrap_ci_of_mean was asked for "
                    f"'{self.bootstrap_ci_of_mean.method_intended}', but my "
                    f"ci_method is '{self.ci_method}'"
                )

    # Public API ------------------------------------------------------------- #

    def __str__(self) -> str:
        """
        Return my printed form: the mean, then every subset. From SR1 in
        example_data, k=3, 1000 resamples:

            Subsets of 3 raters, Fleiss' κ, 4 subsets: mean = 0.493 [0.374, 0.603] (95% CI, method: percentile, n=1000), correlated bootstrap
              199 subjects; 4 raters; unweighted; each subset on the subjects at least two of its raters rated; seed 42
                raters                      κ  95% CI          subjects
                rater0, rater1, rater2  0.514  [0.376, 0.642]       199
                ...

        An independent mean adds a "!" line under the first. Above
        MAX_ROWS_PRINTED subsets, a line points to to_frame() instead of
        the list. See PermutationResult._printed.
        """
        name = result_class_for(self.coefficient_name).PRINTED_NAME
        word = "subset" if self.n_subsets == 1 else "subsets"
        return self._printed(
            title=f"Subsets of {self.subset_k} raters, {name}, {self.n_subsets:,} {word}",
            mean=self.mean_over_subsets,
            mean_ci=self.bootstrap_ci_of_mean,
            mean_method=self.bootstrap_mean_method,
            unit="subset",
            units="subsets",
            pool="the subjects at least two of its raters rated",
        )

    def _unit_results(self) -> dict:
        return self.subset_results

    def summary(self) -> dict:
        """
        Return observed and bootstrap statistics in plain Python types.

        Returns
        -------
        dict
            PermutationResult's keys (coefficient_name, chance_model,
            ci_method, weights_type, weight_matrix, random_state, balance,
            raters); subset_k, n_subsets, mean_over_subsets; subset_results,
            a list with one entry per subset: ``{"raters": [names],
            "positions": [i, j], "result": its own summary or
            {"not_computed": reason}}``; and, when the mean was
            bootstrapped, bootstrap_mean_method, mean_ci (with its draw
            counts), mean_ci_lower, mean_ci_upper, bootstrap_draws_mean and
            bootstrap_se (the mean and standard error of the usable draws of
            the mean, None when too few are usable).
        """
        result = super().summary()

        # Observed
        result["subset_k"] = self.subset_k
        result["n_subsets"] = self.n_subsets
        result["mean_over_subsets"] = float(self.mean_over_subsets)
        result["subset_results"] = self._unit_summaries(self.subset_results)

        # Bootstrap
        if self.bootstrap_mean_method is not None:
            result["bootstrap_mean_method"] = self.bootstrap_mean_method

        if self.bootstrap_ci_of_mean is not None:
            result["mean_ci"] = self.bootstrap_ci_of_mean.summary()
            result["mean_ci_lower"] = self.bootstrap_ci_of_mean.lower
            result["mean_ci_upper"] = self.bootstrap_ci_of_mean.upper

        if self.bootstrap_ci_of_mean is not None:
            draws = self.bootstrap_ci_of_mean.draws
            if isinstance(draws, NotComputed):
                result["bootstrap_draws_mean"] = draws.summary()
                result["bootstrap_se"] = draws.summary()
            else:
                mean, se = self.bootstrap_ci_of_mean.compute_draw_moments()
                result["bootstrap_draws_mean"] = mean
                result["bootstrap_se"] = se

        return result
