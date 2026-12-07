"""Result for multi-k subset permutation analysis."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ..analyzer_results import result_class_for
from .permutation_result import INDEPENDENT_MEAN_CAVEAT, PermutationResult
from .subset_permutation_result import SubsetPermutationResult

if TYPE_CHECKING:
    import pandas as pd

    from ...data_profiles.balance_profile import BalanceProfile
    from ...data_profiles.rater_profile import RaterProfile

_ERROR_PREFIX = "[MultiKSubsetResult] Error"


@dataclass(frozen=True, kw_only=True)
class MultiKSubsetResult(PermutationResult):
    """
    I am the result of computing a coefficient across one or more subset sizes.

    My parent is PermutationResult. I inherit coefficient_name from
    PermutationResult, and balance_profile, rater_profile, ci_method,
    weights_type, weight_matrix and random_state from PanelResult.

    I wrap one SubsetPermutationResult per k value. Whether the user
    requested subset_k=3, subset_k=[2, 3, 4], or subset_k="all", the
    analysis always produces me. A single k produces a dict with one key --
    the structure is identical either way, so the visualizer has one code
    path.

    Each per-k result is a complete SubsetPermutationResult with its own
    subset_results, mean_over_subsets, and (optionally) its own bootstrap
    of the mean. "Average agreement among pairs" and "average
    agreement among triples" are different quantities, so each k gets
    its own mean bootstrap.

    I carry the shared metadata (coefficient_name, ci_method,
    balance_profile) once at my level. Every per-k result shares these
    values -- I validate that on construction.

    Attributes
    ----------
    coefficient_name : str
        Which coefficient was computed, by the name a config uses, e.g.
        "cohen_kappa" (from PermutationResult).
    balance_profile : BalanceProfile
        How many ratings each subject has (from PanelResult). For me:
        the full panel's, shared by every k.
    rater_profile : RaterProfile
        Who the raters are, how much each rated, how much each pair
        overlapped (from PanelResult). For me: the panel's raters,
        shared by every k.
    ci_method : str
        The interval method (from PanelResult). For me: "percentile" or
        "bca", for every subset of every k.
    weights_type : str
        The weighting: "identity" (unweighted), "linear", "quadratic" or
        "custom" (from PanelResult). For me: every subset of every k was
        computed with it.
    weight_matrix : list[list[float]] | None
        The weight matrix that was used, as nested lists; None exactly
        when weights_type is "identity" (from PanelResult).
    random_state : int | None
        The seed the analysis was run with; None exactly when my
        interval is parametric, which uses no random numbers (from
        PanelResult). For me: never None, since every subset is
        bootstrapped; every k's streams are spawned from it.
    per_k_results : dict[int, SubsetPermutationResult]
        One result per subset size. Keys are k values (each >= 2),
        values are complete SubsetPermutationResult objects.
    ks : list[int]
        Sorted list of k values that were computed. Must match
        per_k_results keys.
    """

    # Attribute declaration

    # Inherited from parent class PanelResult
    balance_profile: BalanceProfile
    rater_profile: RaterProfile
    ci_method: str
    weights_type: str
    weight_matrix: list[list[float]] | None
    random_state: int | None

    # Inherited from parent class PermutationResult
    coefficient_name: str

    # Multi-k container
    per_k_results: dict[int, SubsetPermutationResult]
    ks: list[int]  # sorted

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate multi-k subset result attributes."""

        # My parents' checks first, so mine can rely on what they checked
        try:
            super().__post_init__()
        except (ValueError, TypeError) as exc:
            raise type(exc)(f"{_ERROR_PREFIX}: {exc}") from exc

        # Validate ks
        if not isinstance(self.ks, list):
            raise TypeError(
                f"{_ERROR_PREFIX}: ks must be list, "
                f"got {type(self.ks).__name__}"
            )
        if len(self.ks) == 0:
            raise ValueError(
                f"{_ERROR_PREFIX}: ks must not be empty"
            )
        for i, k in enumerate(self.ks):
            # bool is a subclass of int in Python (PEP 285), so True would pass as 1
            if isinstance(k, bool) or not isinstance(
                k, (int, np.integer)
            ):
                raise TypeError(
                    f"{_ERROR_PREFIX}: ks elements must be int, "
                    f"got {type(k).__name__} at index {i}"
                )
            if k < 2:
                raise ValueError(
                    f"{_ERROR_PREFIX}: ks values must be >= 2, "
                    f"got {k} at index {i}"
                )
        if self.ks != sorted(self.ks):
            raise ValueError(
                f"{_ERROR_PREFIX}: ks must be sorted, got {self.ks}"
            )
        if len(self.ks) != len(set(self.ks)):
            raise ValueError(
                f"{_ERROR_PREFIX}: ks must not contain duplicates, "
                f"got {self.ks}"
            )

        # Validate per_k_results
        if not isinstance(self.per_k_results, dict):
            raise TypeError(
                f"{_ERROR_PREFIX}: per_k_results must be dict, "
                f"got {type(self.per_k_results).__name__}"
            )

        # Keys must match ks
        if set(self.per_k_results.keys()) != set(self.ks):
            raise ValueError(
                f"{_ERROR_PREFIX}: per_k_results keys "
                f"{sorted(self.per_k_results.keys())} do not match "
                f"ks {self.ks}"
            )

        # Each value must be a SubsetPermutationResult
        for k, result in self.per_k_results.items():
            if not isinstance(result, SubsetPermutationResult):
                raise TypeError(
                    f"{_ERROR_PREFIX}: per_k_results[{k}] must be "
                    f"SubsetPermutationResult, got "
                    f"{type(result).__name__}"
                )

        # Cross-validate: every per-k result must share our metadata
        for k, result in self.per_k_results.items():
            if result.coefficient_name != self.coefficient_name:
                raise ValueError(
                    f"{_ERROR_PREFIX}: per_k_results[{k}] has "
                    f"coefficient_name='{result.coefficient_name}', "
                    f"expected '{self.coefficient_name}'"
                )
            if result.ci_method != self.ci_method:
                raise ValueError(
                    f"{_ERROR_PREFIX}: per_k_results[{k}] has "
                    f"ci_method='{result.ci_method}', "
                    f"expected '{self.ci_method}'"
                )
            if result.balance_profile is not self.balance_profile:
                raise ValueError(
                    f"{_ERROR_PREFIX}: per_k_results[{k}] has a "
                    f"different balance_profile than the parent"
                )
            if result.rater_profile is not self.rater_profile:
                raise ValueError(
                    f"{_ERROR_PREFIX}: per_k_results[{k}] has a "
                    f"different rater_profile than the parent"
                )
            if (
                result.weights_type != self.weights_type
                or result.weight_matrix != self.weight_matrix
            ):
                raise ValueError(
                    f"{_ERROR_PREFIX}: per_k_results[{k}] was weighted "
                    f"'{result.weights_type}', but the parent says "
                    f"'{self.weights_type}'"
                )
            # Every k's bootstraps were spawned from the analysis's one seed
            if result.random_state != self.random_state:
                raise ValueError(
                    f"{_ERROR_PREFIX}: per_k_results[{k}] records "
                    f"random_state {result.random_state}, but the parent's is "
                    f"{self.random_state}"
                )
            if result.subset_k != k:
                raise ValueError(
                    f"{_ERROR_PREFIX}: per_k_results[{k}] has "
                    f"subset_k={result.subset_k}, expected {k}"
                )

    # Public API ------------------------------------------------------------- #

    def __getitem__(self, k: int) -> SubsetPermutationResult:
        """
        Access a specific k's result.

        Parameters
        ----------
        k : int
            The subset size to retrieve.

        Returns
        -------
        SubsetPermutationResult
            The result for that subset size.

        Raises
        ------
        KeyError
            If k is not in ks.
        """
        if k not in self.per_k_results:
            raise KeyError(
                f"{_ERROR_PREFIX}: k={k} not in results. "
                f"Available: {self.ks}"
            )
        return self.per_k_results[k]

    def __len__(self) -> int:
        """Return the number of k values computed."""
        return len(self.ks)

    def __iter__(self):
        """Iterate over k values in sorted order."""
        return iter(self.ks)

    def __str__(self) -> str:
        """
        Return my printed form: one line per k. From SR1 in example_data,
        subset_k="all", 1000 resamples:

            Subsets, Fleiss' κ: 199 subjects, 4 raters, unweighted
              k=2   6 subsets   mean 0.492   [0.369, 0.603]
              k=3   4 subsets   mean 0.493   [0.374, 0.603]
              k=4   1 subset    mean 0.493   [0.373, 0.603]
              intervals: 95% CI, method: percentile, n=1000, correlated bootstrap, seed 42

        Each k's full list prints from print(result.per_k_results[k]). A k
        whose bootstrap ran and produced nothing says so, rather than
        printing like a k that was never bootstrapped, and failed draws or a
        fallback are named on that k's line: an interval from a fraction of
        its draws is not the same claim as one from all of them. An
        independent mean adds the "!" line.
        """
        name = result_class_for(self.coefficient_name).PRINTED_NAME
        bp = self.balance_profile
        # Weighted as the coefficient's own result says it, e.g. 'quadratic weights'
        weights = ""
        if self._accepts_weights():
            from ..analyzer_results.point_estimate_result import PointEstimateResult

            weights = f", {PointEstimateResult._weights_phrase(self.weights_type)}"
        lines = [f"Subsets, {name}: {bp.n_subjects:,} subjects, {self._raters_phrase()}{weights}"]

        first_ci, method = None, None
        rows = []
        for k in self.ks:
            r = self.per_k_results[k]
            word = "subset" if r.n_subsets == 1 else "subsets"
            mean_ci = r.bootstrap_ci_of_mean
            if mean_ci is None:
                interval = ""
            elif not mean_ci.is_defined:
                interval = "no CI: every draw failed"
            else:
                interval = f"[{mean_ci.lower:.3f}, {mean_ci.upper:.3f}]"
                notes = mean_ci.notes()
                if notes:
                    interval += f"  {'; '.join(notes)}"
            if mean_ci is not None and first_ci is None:
                first_ci, method = mean_ci, r.bootstrap_mean_method
            rows.append((f"k={k}", f"{r.n_subsets:,} {word}", f"mean {r.mean_over_subsets:.3f}", interval))

        widths = [max(len(row[i]) for row in rows) for i in range(3)]
        for row in rows:
            cells = [f"{row[i]:<{widths[i]}}" for i in range(3)] + ([row[3]] if row[3] else [])
            lines.append("  " + "   ".join(cells).rstrip())

        if first_ci is None:
            lines.append("  no interval for the mean")
        else:
            lines.append(
                f"  intervals: {first_ci.confidence_level:.0%} CI, "
                f"method: {first_ci.method_intended}, n={first_ci.n_resamples}, "
                f"{method} bootstrap, {self._seed_phrase()}"
            )
            if method == "independent":
                lines.append(f"  ! {INDEPENDENT_MEAN_CAVEAT}")
        return "\n".join(lines)

    def to_frame(self) -> pd.DataFrame:
        """
        Every subset of every k as a row of a pandas DataFrame.

        Each k's own frame (see PermutationResult.to_frame), stacked in
        order of k, with a first column k saying which size the row is.
        ``result.to_frame().to_csv("subsets.csv")`` writes them all.

        Returns
        -------
        pd.DataFrame
            Column k, then the columns of PermutationResult.to_frame.
        """
        import pandas as pd

        frames = []
        for k in self.ks:
            frame = self.per_k_results[k].to_frame()
            frame.insert(0, "k", k)
            frames.append(frame)
        return pd.concat(frames, ignore_index=True)

    def summary(self) -> dict:
        """
        Return all k results in plain Python types.

        Returns
        -------
        dict
            PermutationResult's keys (coefficient_name, chance_model,
            ci_method, weights_type, weight_matrix, random_state, balance,
            raters) plus ks (list of k values) and per_k (dict keyed by k,
            each value being that k's summary()).
        """
        result = super().summary()
        result["ks"] = list(self.ks)
        result["per_k"] = {
            k: self.per_k_results[k].summary()
            for k in self.ks
        }
        return result
