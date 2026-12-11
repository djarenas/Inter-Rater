"""Pairwise permutation analysis. Runs a coefficient across every
C(n_raters, 2) rater pair.

Runs the three computations described in README.md:

- A (observed): coefficient for each pair, subjects per pair, mean.
- B (per-pair bootstrap): resample subjects within each pair, produce
  per-pair distributions and CIs.
- C (mean bootstrap, optional): correlated (global resample, all pairs on the
  same draw) or independent (sample from B's per-pair distributions,
  picked while B runs; see IndependentMeanDraws).

All three use the same estimator callable (EstimatorInput -> float),
resolved by the parent.
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

import numpy as np

from ...contracts import EMPTY
from ...intermediates.results.ci_results import (
    BootstrapCIResult,
    EmptyBootstrapCIResult,
)
from .independent_mean_draws import IndependentMeanDraws
from .permutation_analysis import PermutationAnalysis

if TYPE_CHECKING:
    from ...data_objects.ratings import Ratings
    from ...intermediates.data_profiles.balance_profile import BalanceProfile
    from ...intermediates.data_profiles.rater_profile import RaterProfile
    from ...intermediates.estimator_parts.estimator_input import EstimatorInput
    from ...intermediates.results.permutation_results.pairwise_permutation_result import (
        PairwisePermutationResult,
    )
    from ..configs.pairwise_permutation_config import PairwisePermutationConfig
    from .rater_combinations import Estimator

_ERROR_PREFIX = "[PairwisePermutationAnalysis] Error"


class PairwisePermutationAnalysis(PermutationAnalysis):
    """
    I run a pairwise coefficient across every C(n_raters, 2) rater pair.

    The parent already validated the ratings and config, applied the
    injection, built the profiles and the EstimatorInput (the ratings with
    K and weights), and resolved the estimator. I own ``run()``, which
    executes Computations A, B, and C and returns a
    ``PairwisePermutationResult``.

    A and B run always (the analyzer config requires n_resamples >= 1).
    C runs if ``bootstrap_mean_config`` is not None.
    """

    # Attribute declarations

    # Inherited from parent class PermutationAnalysis
    ratings: Ratings
    config: PairwisePermutationConfig
    balance_profile: BalanceProfile
    rater_profile: RaterProfile
    estimator_input: EstimatorInput
    estimator: Estimator

    # Constructor -------------------------------------------------------- #

    def __init__(
        self, ratings: Ratings, config: PairwisePermutationConfig
    ) -> None:
        """
        Initialize pairwise permutation analysis.

        Parameters
        ----------
        ratings : Ratings
            The ratings data.
        config : PairwisePermutationConfig
            Configuration for pairwise permutation analysis.

        Raises
        ------
        TypeError
            If config is not PairwisePermutationConfig, or ratings is not
            Ratings.
        ValueError
            If the run would compute the coefficient more than
            config.max_evaluations times, or the parent refuses the data
            (Conger's kappa on incomplete data, balanced_data_only on an
            unbalanced panel, or weights on a coefficient without a
            weighted form).
        """
        from ..configs.pairwise_permutation_config import (
            PairwisePermutationConfig as _PPC,
        )

        if not isinstance(config, _PPC):
            raise TypeError(
                f"{_ERROR_PREFIX}: config must be "
                f"PairwisePermutationConfig, "
                f"got {type(config).__name__}"
            )

        try:
            super().__init__(ratings, config)
        except (TypeError, ValueError) as e:
            raise type(e)(
                f"{_ERROR_PREFIX}: parent init failed: {e}"
            ) from e

        # Before anything runs: refuse a run above max_evaluations
        n_pairs = math.comb(self.ratings.n_raters, 2)
        try:
            self._check_cost({2: n_pairs}, "pairs")
        except ValueError as e:
            raise ValueError(f"{_ERROR_PREFIX}: {e}") from e

    # Public API --------------------------------------------------------- #

    def run(self) -> PairwisePermutationResult:
        """
        Execute pairwise permutation analysis.

        Runs Computations A and B (always) and C (if bootstrap_mean_config
        is set). Assembles all results into a ``PairwisePermutationResult``.

        Returns
        -------
        PairwisePermutationResult
            Observed values, per-pair bootstrap, and the optional mean
            bootstrap.
        """
        from ...intermediates.results.permutation_results.pairwise_permutation_result import (
            PairwisePermutationResult,
        )

        coc = self.config.config_of_coefficient
        bmc = self.config.bootstrap_mean_config

        # Computation A -- always
        pairwise_values, subjects_per_pair, mean_over_pairs = (
            self._compute_observed()
        )

        # The pairs the point estimate averaged. Every draw of the mean uses
        # exactly these, so it estimates the same quantity.
        defined_pairs = sorted(
            p for p, v in pairwise_values.items() if not np.isnan(v)
        )

        # The independent mean picks from each pair's draws while B makes
        # them, so B can toss them when keep_draws is false.
        independent = (
            IndependentMeanDraws(defined_pairs, coc.n_resamples, coc.random_state)
            if bmc is not None and bmc.method == "independent" else None
        )

        # Computation B -- always
        pairwise_cis = (
            self._compute_per_pair_bootstrap(pairwise_values, independent)
        )

        # Computation C -- if mean bootstrap requested
        mean_ci = None
        mean_method = None
        if bmc is not None:
            mean_method = bmc.method
            mean_ci = self._compute_mean_bootstrap(
                independent, mean_over_pairs, defined_pairs
            )

        n_pairs = len(pairwise_values)
        pair_results = self._unit_results(
            pairwise_values, subjects_per_pair, pairwise_cis,
        )

        return PairwisePermutationResult(
            coefficient_name=self.config.coefficient_to_compute,
            ci_method=coc.ci_method,
            balance_profile=self.balance_profile,
            rater_profile=self.rater_profile,
            **self._weights_record(),
            random_state=coc.random_state,
            pair_results=pair_results,
            n_pairs=n_pairs,
            mean_over_pairs=mean_over_pairs,
            bootstrap_mean_method=mean_method,
            bootstrap_ci_of_mean=mean_ci,
        )

    # Private helpers ---------------------------------------------------- #

    def _compute_observed(
        self,
    ) -> tuple[dict, dict, float]:
        """
        Computation A: observed values on actual data.

        Calls ``estimate_pairs`` for per-pair coefficients,
        ``subjects_per_subset`` for per-pair subject counts, and
        ``mean_over_subsets`` for the NaN-skipping mean across pairs.

        Returns
        -------
        tuple[dict, dict, float]
            (pairwise_values, subjects_per_pair, mean_over_pairs)
        """
        from .rater_combinations import (
            mean_over_subsets,
            estimate_pairs,
            subjects_per_subset,
        )

        pairwise_values = estimate_pairs(
            self.estimator_input, self.estimator
        )
        subjects_per_pair = subjects_per_subset(
            self.estimator_input, 2
        )
        mean_over_pairs = mean_over_subsets(pairwise_values)

        return pairwise_values, subjects_per_pair, mean_over_pairs

    def _compute_per_pair_bootstrap(
        self,
        pairwise_values: dict,
        independent: IndependentMeanDraws | None,
    ) -> dict:
        """
        Computation B: per-pair bootstrap.

        For each pair: select the two rater columns, find the subjects
        both raters rated, resample those subjects with replacement,
        compute the coefficient on each resample. Produces a bootstrap
        distribution and CI per pair.

        Seeding: ``np.random.SeedSequence`` spawns one child seed per
        pair from ``config_of_coefficient.random_state``, so each pair
        gets a reproducible but independent RNG stream.

        Pairs with fewer than 2 shared subjects have nothing to resample.
        They receive a NaN distribution and an interval whose
        ``method_used`` is None: no method ran, which is a different
        statement from an interval that could not be computed.

        Each pair's draws are used for its interval and, for the
        independent mean, picked from; then they are kept only if
        keep_draws is true. So with keep_draws false, memory holds one
        pair's draws at a time.

        Parameters
        ----------
        pairwise_values : dict
            Point estimates from Computation A, used for CI computation.
        independent : IndependentMeanDraws | None
            The independent mean, built as each pair's draws are made.
            None unless the independent mean was requested.

        Returns
        -------
        dict[pair -> BootstrapCIResult]
            Each pair's interval, holding its draws, or NotComputed in their
            place when keep_draws is false.
        """
        coc = self.config.config_of_coefficient
        n_resamples = coc.n_resamples
        alpha = coc.alpha
        ci_method = coc.ci_method
        keep_draws = self.config.keep_draws

        # Every draw and jackknife value obeys the one rule for whether a
        # pair has a coefficient (subset_problem)
        from .rater_combinations import estimate_subset

        # Spawn one child seed per pair for reproducibility
        ss = np.random.SeedSequence(coc.random_state)
        pairs = sorted(pairwise_values.keys())
        child_seeds = ss.spawn(len(pairs))

        cis: dict[tuple, BootstrapCIResult] = {}

        for pair, seed in zip(pairs, child_seeds):
            rng = np.random.default_rng(seed)

            # Select the two rater columns
            pair_data = self.estimator_input.select_raters(
                np.array(pair)
            )

            # Find subjects both raters rated
            present = pair_data.category_index != EMPTY
            shared = np.flatnonzero(present[:, 0] & present[:, 1])

            if shared.size < 2:
                # Fewer than two shared subjects: no coefficient, so every
                # draw fails and no method runs. The result says so instead
                # of carrying bare NaNs.
                cis[pair] = EmptyBootstrapCIResult(
                    lower=float("nan"),
                    upper=float("nan"),
                    alpha=alpha,
                    method_intended=ci_method,
                    method_used=None,
                    n_resamples=n_resamples,
                    n_failed=n_resamples,
                    draws=np.full(n_resamples, np.nan),
                )
                if not keep_draws:
                    cis[pair] = self._without_draws(cis[pair])
                continue

            # Bootstrap loop: resample shared subjects with replacement
            draws = np.empty(n_resamples, dtype=np.float64)
            for b in range(n_resamples):
                resampled = rng.choice(
                    shared, size=shared.size, replace=True
                )
                draws[b] = estimate_subset(
                    pair_data.take_subjects(resampled), self.estimator
                )

            if independent is not None:
                independent.add(pair, draws)
            point = pairwise_values[pair]

            # BCa's jackknife uses only the pair's shared subjects (see
            # README.md, "BCa for a pair: Use only the subjects shared by
            # the pair").
            def _jackknife(pd=pair_data, sh=shared) -> np.ndarray:
                return np.array([
                    estimate_subset(
                        pd.take_subjects(np.delete(sh, i)),
                        self.estimator,
                    )
                    for i in range(sh.size)
                ], dtype=np.float64)

            cis[pair] = self._compute_ci(
                draws, point, ci_method, alpha, jackknife_fn=_jackknife
            )
            # The interval checked its bounds against the draws when it was
            # built; with keep_draws false they go now, one pair at a time
            if not keep_draws:
                cis[pair] = self._without_draws(cis[pair])

        return cis

    def _compute_mean_bootstrap(
        self,
        independent: IndependentMeanDraws | None,
        mean_over_pairs: float,
        defined_pairs: list,
    ) -> BootstrapCIResult:
        """
        Computation C: mean bootstrap.

        Two paths based on ``bootstrap_mean_config.method``:

        **Correlated:** Resample subjects globally. For each draw,
        recompute all C(n_raters, 2) pair coefficients on the same resampled
        subjects, then average. Preserves the correlation between pairs
        sharing a rater. Cost: n_resamples x C(n_raters, 2).

        **Independent:** Sample from B's per-pair distributions. For
        each draw, pick one value from each pair's bootstrap
        distribution, average. Ignores the covariance between pairs
        sharing a rater, so when that covariance is positive the interval
        is too narrow.
        Cost: 0 estimator calls; the picks were made while B ran (see
        IndependentMeanDraws), so here they are only read off.

        Parameters
        ----------
        independent : IndependentMeanDraws | None
            The independent mean, built during B. Required for the
            independent path; None for correlated.
        mean_over_pairs : float
            Point estimate of the mean from A, used for CI computation.
        defined_pairs : list
            The pairs defined at the point estimate. A draw in which any of
            them is undefined is NaN, so the interval counts it as failed
            rather than averaging the other pairs.

        Returns
        -------
        BootstrapCIResult
            The mean's interval, holding its draws.
        """
        # The mean uses the coefficient's draw count, interval method, level
        # and seed. The per-combination draws use child streams spawned from
        # that seed, so the mean's stream is distinct from all of them.
        bmc = self.config.bootstrap_mean_config
        coc = self.config.config_of_coefficient
        n_resamples = coc.n_resamples

        if bmc.method == "correlated":
            rng = np.random.default_rng(coc.random_state)
            mean_distribution = self._mean_bootstrap_correlated(
                defined_pairs, n_resamples, rng
            )
        elif bmc.method == "independent":
            mean_distribution = independent.draws()
        else:
            raise ValueError(
                f"{_ERROR_PREFIX}: unknown bootstrap mean method "
                f"'{bmc.method}'. Expected 'correlated' or "
                f"'independent'."
            )

        # BCa needs a jackknife. The correlated mean resamples subjects, so
        # leaving out one subject at a time matches it. The independent mean
        # resamples per-pair draws, not subjects, so it has no jackknife and
        # _compute_ci refuses BCa for it.
        jackknife_fn = (
            (lambda: self._mean_jackknife_correlated(defined_pairs))
            if bmc.method == "correlated" else None
        )

        mean_ci = self._compute_ci(
            mean_distribution,
            mean_over_pairs,
            coc.ci_method,
            coc.alpha,
            jackknife_fn=jackknife_fn,
        )

        return mean_ci

    def _mean_jackknife_correlated(self, defined_pairs: list) -> np.ndarray:
        """
        Calculate leave-one-subject-out means, for the correlated mean's
        acceleration.

        For each subject in turn: remove it from the whole panel, compute every
        pair's coefficient, and average over defined_pairs. This matches
        ``_mean_bootstrap_correlated``, which resamples the whole panel.

        Parameters
        ----------
        defined_pairs : list
            The pairs defined at the point estimate; see
            ``mean_over_same_subsets``.

        Returns
        -------
        np.ndarray
            Shape (n_subjects,). NaN entries mark leave-one-out data on which
            a defined pair became undefined.
        """
        from .rater_combinations import (
            mean_over_same_subsets,
            estimate_pairs,
        )

        n_subjects = self.estimator_input.n_subjects
        all_rows = np.arange(n_subjects)

        return np.array([
            mean_over_same_subsets(
                estimate_pairs(
                    self.estimator_input.take_subjects(
                        np.delete(all_rows, i)
                    ),
                    self.estimator,
                ),
                defined_pairs,
            )
            for i in range(n_subjects)
        ], dtype=np.float64)

    def _mean_bootstrap_correlated(
        self,
        defined_pairs: list,
        n_resamples: int,
        rng: np.random.Generator,
    ) -> np.ndarray:
        """
        Correlated mean bootstrap: global subject resampling.

        For each draw: resample all subjects with replacement, compute
        every pair's coefficient on the same resampled data, average.
        The correlation between pairs sharing a rater is preserved
        because they see the same resampled subjects.

        Parameters
        ----------
        defined_pairs : list
            The pairs defined at the point estimate. A draw in which any of
            them is undefined is NaN, not the mean of the others.
        n_resamples : int
            Number of bootstrap draws.
        rng : np.random.Generator
            Seeded random number generator.

        Returns
        -------
        np.ndarray
            Mean coefficient per draw, shape (n_resamples,).
        """
        from .rater_combinations import (
            mean_over_same_subsets,
            estimate_pairs,
        )

        n_subjects = self.estimator_input.n_subjects
        mean_draws = np.empty(n_resamples, dtype=np.float64)

        for b in range(n_resamples):
            resampled_rows = rng.choice(
                n_subjects, size=n_subjects, replace=True
            )
            resampled_data = self.estimator_input.take_subjects(
                resampled_rows
            )
            pair_values = estimate_pairs(resampled_data, self.estimator)
            mean_draws[b] = mean_over_same_subsets(pair_values, defined_pairs)

        return mean_draws
