"""Result of a test that draws its null distribution."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .hypothesis_test_result import HypothesisTestResult, check_number


@dataclass(frozen=True, kw_only=True)
class SimulatedNullTestResult(HypothesisTestResult):
    """
    I am the abstract base of the results of tests that draw their null.

    p_value must follow from the counts (``compute_p_value``), so anyone
    can recompute it.

    Attributes
    ----------
    null_distribution : np.ndarray
        The coefficient on each draw; NaN where it was undefined. Left out
        of == and repr.
    n_resamples : int
        Draws requested; the length of null_distribution.
    n_usable : int
        Draws whose coefficient was defined.
    n_at_or_above, n_at_or_below : int
        Usable draws at or above, and at or below, the point estimate.
    random_state : int
        Seed of the draws.
    """

    # Attribute declarations
    # Inherited from parent class HypothesisTestResult
    null_hypothesis: str
    coefficient_name: str
    weights_type: str
    weight_matrix: list[list[float]] | None
    point_estimate: float
    alternative: str
    alpha: float
    p_value: float
    reject_null: bool
    # Populated at this level
    # "= field(...)" is not a default: null_distribution must be passed. It
    # leaves the array out of == (arrays compare element by element) and
    # out of repr (thousands of draws)
    null_distribution: np.ndarray = field(compare=False, repr=False)
    n_resamples: int
    n_usable: int
    n_at_or_above: int
    n_at_or_below: int
    random_state: int

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate the shared fields, the draws and the counts."""
        super().__post_init__()
        prefix = self._error_prefix
        null = self.null_distribution
        if not isinstance(null, np.ndarray) or null.ndim != 1:
            raise TypeError(
                f"{prefix}: null_distribution must be a 1-D np.ndarray, "
                f"got {type(null).__name__}."
            )
        for name in (
            "n_resamples", "n_usable", "n_at_or_above", "n_at_or_below",
            "random_state",
        ):
            check_number(getattr(self, name), name, prefix, integer=True)
        if null.size != self.n_resamples:
            raise ValueError(
                f"{prefix}: null_distribution has {null.size} draws, but "
                f"n_resamples is {self.n_resamples}."
            )
        usable = int(np.count_nonzero(~np.isnan(null)))
        if not 1 <= self.n_usable == usable:
            raise ValueError(
                f"{prefix}: n_usable is {self.n_usable}, but "
                f"null_distribution has {usable} defined draws (at least "
                f"1 needed)."
            )
        for name in ("n_at_or_above", "n_at_or_below"):
            if not 0 <= getattr(self, name) <= self.n_usable:
                raise ValueError(
                    f"{prefix}: {name} must be in [0, n_usable="
                    f"{self.n_usable}], got {getattr(self, name)}."
                )
        if self.random_state < 0:
            raise ValueError(
                f"{prefix}: random_state must be 0 or more, "
                f"got {self.random_state}."
            )
        expected = self.compute_p_value(
            self.n_at_or_above, self.n_at_or_below, self.n_usable,
            self.alternative,
        )
        if not np.isclose(self.p_value, expected, rtol=0, atol=1e-12):
            raise ValueError(
                f"{prefix}: p_value ({self.p_value}) does not follow from "
                f"the counts: alternative={self.alternative!r} gives "
                f"{expected}."
            )

    # Public API ------------------------------------------------------------- #

    @staticmethod
    def compute_p_value(
        n_at_or_above: int, n_at_or_below: int, n_usable: int,
        alternative: str,
    ) -> float:
        """
        The p-value from the counts.

        "greater": (n_at_or_above + 1) / (n_usable + 1); "less": the same
        with n_at_or_below; "two-sided": twice the smaller, capped at 1.

        The +1 counts the observed data as one of the draws, so p is never
        0 (Phipson & Smyth 2010). Two-sided is Fisher's rule, which reads
        each tail and does not assume the null is centred on 0 (Kulinskaya
        2008); it is also scipy.stats.permutation_test's default.

        References
        ----------
        Kulinskaya, E. (2008). On two-sided p-values for non-symmetric
            distributions. arXiv:0810.2124.
        Phipson, B., & Smyth, G. K. (2010). Permutation P-values should never
            be zero: calculating exact P-values when permutations are randomly
            drawn. Statistical Applications in Genetics and Molecular Biology,
            9(1), Article 39.
        """
        greater = (n_at_or_above + 1) / (n_usable + 1)
        less = (n_at_or_below + 1) / (n_usable + 1)
        if alternative == "greater":
            return greater
        if alternative == "less":
            return less
        return min(1.0, 2.0 * min(greater, less))

    def null_reference(self) -> np.ndarray:
        """The draws."""
        return self.null_distribution

    # Private helpers -------------------------------------------------------- #

    def _detail_lines(self) -> list[str]:
        if self.n_usable < self.n_resamples:
            draws = f"{self.n_usable} of {self.n_resamples} draws usable"
        else:
            draws = f"{self.n_resamples} draws"
        lines = [draws, f"seed {self.random_state}"]
        if self.alternative == "two-sided":
            lines.append(
                "two-sided p is twice the smaller one-sided p (Fisher's "
                "rule; Kulinskaya 2008)"
            )
        return lines

    def _summary_details(self) -> dict:
        return {
            "null_mean": float(np.nanmean(self.null_distribution)),
            "n_resamples": int(self.n_resamples),
            "n_usable": int(self.n_usable),
            "n_at_or_above": int(self.n_at_or_above),
            "n_at_or_below": int(self.n_at_or_below),
            "random_state": int(self.random_state),
        }
