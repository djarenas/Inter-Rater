"""Result of a hypothesis test for inter-rater agreement coefficients."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ..estimator_parts.weights import Weights

_ERROR_PREFIX = "[HypothesisTestResult] Error"

# The fields only one method fills; the other method must leave them None
_PARAMETRIC_FIELDS = ("z_statistic", "null_variance", "null_variance_reference")
_PERMUTATION_FIELDS = (
    "null_distribution", "n_resamples", "scheme", "random_state",
    "n_usable", "n_at_or_above", "n_at_or_below",
)

# A permutation test's null is "raters rate independently". For these chance
# models the coefficient is not 0 under that null, so the printout states the
# null in words and gives the mean of the shuffles instead of "= 0".
_NOT_ZERO_UNDER_INDEPENDENCE = ("gwet", "uniform")


@dataclass(frozen=True, kw_only=True)
class HypothesisTestResult:
    """
    I hold the result of a hypothesis test against H₀: coefficient = 0.

    I store the test outcome and enough metadata to interpret it.
    Different methods produce different statistics: z_statistic
    is only meaningful for parametric_null, while null_distribution
    is only meaningful for permutation.

    I am not a PanelResult: I carry no profiles, only what the test needs
    to be read on its own.

    For the constructor, every field must be passed, by name. The fields
    of the method that did not run must be None; I refuse any other value
    in those fields.

    Attributes
    ----------
    coefficient_name : str
        Which coefficient was tested, e.g. 'fleiss_kappa'. The string must
        be one of the coefficients in COEFFICIENT_RESULTS in
        ``analyzer_results``.
    weights_type : str
        The weighting the coefficient was tested with: "identity"
        (unweighted), "linear", "quadratic" or "custom".
    weight_matrix : list[list[float]] | None
        The matrix used; None exactly when weights_type is "identity".
    alternative : str
        "two-sided", "greater" or "less".
    p_value : float
        The p-value of the test, for the alternative recorded in
        ``alternative``. Must be in [0, 1].
    alpha : float
        The significance level used. Must be in (0, 1).
    reject_null : bool
        Whether H₀ is rejected at the given alpha. Must be consistent
        with p_value and alpha.
    method : str
        The method used: "permutation" or "parametric_null".
    point_estimate : float
        The observed point estimate being tested. Must not be NaN: an
        undefined coefficient has no agreement to test.
    z_statistic : float | None
        Z-score (parametric_null only, None for permutation).
    null_variance : float | None
        The null variance used (parametric_null only). Must be >= 0.
    null_variance_reference : str | None
        Where the null variance formula comes from, e.g. "Fleiss, Nee &
        Landis (1979), Eq. 12" (parametric_null only).
    null_distribution : np.ndarray | None
        The permutation distribution (permutation only, None for parametric).
    n_resamples : int | None
        Number of permutations performed (permutation only). Must be >= 1.
    n_usable : int | None
        Permutations whose coefficient was defined (permutation only).
        Draws that came out NaN are skipped, and this attribute says how
        many were left. Cannot be larger than n_resamples.
    n_at_or_above : int | None
        Usable permutations at or above the observed point_estimate
        (permutation only).
    n_at_or_below : int | None
        Usable permutations at or below the observed point_estimate
        (permutation only).
    scheme : str | None
        The permutation scheme: "within_rater_shuffle" or
        "pool_and_redistribute" (permutation only).
    random_state : int | None
        The seed of the permutations (permutation only).

    For a permutation test, p_value must follow from the counts, as
    in Phipson & Smyth (2010), counting the observed data as one of the
    possible arrangements::

        greater:   (n_at_or_above + 1) / (n_usable + 1)
        less:      (n_at_or_below + 1) / (n_usable + 1)
        two-sided: min(1, 2 * min(greater, less))

    so anyone reading the result can recompute the p-value from it.
    """

    # What was tested
    coefficient_name: str
    weights_type: str
    weight_matrix: list[list[float]] | None
    point_estimate: float

    # The test and its outcome
    method: str
    alternative: str
    p_value: float
    alpha: float
    reject_null: bool

    # Parametric-null fields (None for permutation)
    z_statistic: float | None
    null_variance: float | None
    null_variance_reference: str | None

    # Permutation fields (None for parametric)
    # Despite the "=", this is not a default value: null_distribution must
    # still be passed. In a dataclass, "= field(...)" attaches settings to an
    # attribute. These two leave null_distribution out of the == and repr
    # methods that dataclass writes automatically: arrays compared with ==
    # give many True/False values, not one, and thousands of permutations
    # would flood the print.
    null_distribution: np.ndarray | None = field(compare=False, repr=False)
    n_resamples: int | None
    scheme: str | None
    random_state: int | None
    n_usable: int | None
    n_at_or_above: int | None
    n_at_or_below: int | None

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate hypothesis test result attributes."""

        # Refuse an undefined coefficient first. Every comparison with NaN
        # is False, so a permutation test on it counts no null value as
        # extreme and reports p = 0: a rejection about a number that
        # does not exist.
        if (
            isinstance(self.point_estimate, (int, float, np.integer, np.floating))
            and not isinstance(self.point_estimate, bool)
            and np.isnan(self.point_estimate)
        ):
            raise ValueError(
                f"{_ERROR_PREFIX}: the coefficient is undefined (NaN) on "
                f"these ratings, so there is no agreement to test. This "
                f"happens when, for example, every rating is in the same "
                f"category."
            )

        # Validate p_value
        # bool is a subclass of int in Python (PEP 285), so True would pass as 1
        if isinstance(self.p_value, bool) or not isinstance(
            self.p_value, (int, float, np.integer, np.floating)
        ):
            raise TypeError(
                f"{_ERROR_PREFIX}: p_value must be float, "
                f"got {type(self.p_value).__name__}"
            )
        if not (0.0 <= self.p_value <= 1.0):
            raise ValueError(
                f"{_ERROR_PREFIX}: p_value must be in [0, 1], "
                f"got {self.p_value}"
            )

        # Validate alpha
        # bool is a subclass of int in Python (PEP 285), so True would pass as 1
        if isinstance(self.alpha, bool) or not isinstance(
            self.alpha, (int, float, np.integer, np.floating)
        ):
            raise TypeError(
                f"{_ERROR_PREFIX}: alpha must be float, "
                f"got {type(self.alpha).__name__}"
            )
        if not (0.0 < self.alpha < 1.0):
            raise ValueError(
                f"{_ERROR_PREFIX}: alpha must be in (0, 1), "
                f"got {self.alpha}"
            )

        # Validate reject_null
        if not isinstance(self.reject_null, bool):
            raise TypeError(
                f"{_ERROR_PREFIX}: reject_null must be bool, "
                f"got {type(self.reject_null).__name__}"
            )

        # Validate reject_null consistency with p_value and alpha
        # (boundary case p_value == alpha accepts either decision)
        if self.p_value < self.alpha and not self.reject_null:
            raise ValueError(
                f"{_ERROR_PREFIX}: reject_null is False but "
                f"p_value ({self.p_value}) < alpha ({self.alpha})"
            )
        if self.p_value > self.alpha and self.reject_null:
            raise ValueError(
                f"{_ERROR_PREFIX}: reject_null is True but "
                f"p_value ({self.p_value}) > alpha ({self.alpha})"
            )

        # Validate method
        if not isinstance(self.method, str):
            raise TypeError(
                f"{_ERROR_PREFIX}: method must be str, "
                f"got {type(self.method).__name__}"
            )
        if self.method not in {"permutation", "parametric_null"}:
            raise ValueError(
                f"{_ERROR_PREFIX}: method must be 'permutation' or "
                f"'parametric_null', got '{self.method}'"
            )

        # Validate point_estimate
        # bool is a subclass of int in Python (PEP 285), so True would pass as 1
        if isinstance(self.point_estimate, bool) or not isinstance(
            self.point_estimate, (int, float, np.integer, np.floating)
        ):
            raise TypeError(
                f"{_ERROR_PREFIX}: point_estimate must be float, "
                f"got {type(self.point_estimate).__name__}"
            )

        # Validate coefficient_name, from the same registry every result's
        # name comes from
        from .analyzer_results import COEFFICIENT_RESULTS

        if not isinstance(self.coefficient_name, str):
            raise TypeError(
                f"{_ERROR_PREFIX}: coefficient_name must be str, "
                f"got {type(self.coefficient_name).__name__}"
            )
        if self.coefficient_name not in COEFFICIENT_RESULTS:
            raise ValueError(
                f"{_ERROR_PREFIX}: coefficient_name must be one of "
                f"{sorted(COEFFICIENT_RESULTS)}, got {self.coefficient_name!r}"
            )

        # Validate the weighting, as PanelResult validates its own
        Weights.check_weights(
            self.weights_type, self.weight_matrix,
            COEFFICIENT_RESULTS[self.coefficient_name]._ACCEPTS_WEIGHTS,
            _ERROR_PREFIX,
        )

        # Validate alternative: both methods' p-values depend on it
        if self.alternative not in {"two-sided", "greater", "less"}:
            raise ValueError(
                f"{_ERROR_PREFIX}: alternative must be 'two-sided', "
                f"'greater' or 'less', got {self.alternative!r}"
            )

        # Each method fills its own fields and leaves the other's None
        if self.method == "parametric_null":
            mine, other = _PARAMETRIC_FIELDS, _PERMUTATION_FIELDS
        else:
            mine, other = _PERMUTATION_FIELDS, _PARAMETRIC_FIELDS
        for name in mine:
            if getattr(self, name) is None:
                raise ValueError(
                    f"{_ERROR_PREFIX}: {name} must be given for "
                    f"method='{self.method}'"
                )
        for name in other:
            if getattr(self, name) is not None:
                raise ValueError(
                    f"{_ERROR_PREFIX}: {name} must be None for "
                    f"method='{self.method}'"
                )

        # Validate the values of the fields that are set
        if self.z_statistic is not None:
            # bool is a subclass of int in Python (PEP 285), so True would pass as 1
            if isinstance(self.z_statistic, bool) or not isinstance(
                self.z_statistic, (int, float, np.integer, np.floating)
            ):
                raise TypeError(
                    f"{_ERROR_PREFIX}: z_statistic must be float, "
                    f"got {type(self.z_statistic).__name__}"
                )
        if self.null_variance is not None:
            # bool is a subclass of int in Python (PEP 285), so True would pass as 1
            if isinstance(self.null_variance, bool) or not isinstance(
                self.null_variance, (int, float, np.integer, np.floating)
            ):
                raise TypeError(
                    f"{_ERROR_PREFIX}: null_variance must be float, "
                    f"got {type(self.null_variance).__name__}"
                )
            if self.null_variance < 0:
                raise ValueError(
                    f"{_ERROR_PREFIX}: null_variance must be >= 0, "
                    f"got {self.null_variance}"
                )
        if self.null_variance_reference is not None and (
            not isinstance(self.null_variance_reference, str)
            or not self.null_variance_reference.strip()
        ):
            raise ValueError(
                f"{_ERROR_PREFIX}: null_variance_reference must name the "
                f"formula's source, e.g. 'Fleiss, Nee & Landis (1979), "
                f"Eq. 12'; got {self.null_variance_reference!r}"
            )
        if self.null_distribution is not None:
            if not isinstance(self.null_distribution, np.ndarray):
                raise TypeError(
                    f"{_ERROR_PREFIX}: null_distribution must be np.ndarray, "
                    f"got {type(self.null_distribution).__name__}"
                )
        if self.n_resamples is not None:
            # bool is a subclass of int in Python (PEP 285), so True would pass as 1
            if isinstance(self.n_resamples, bool) or not isinstance(
                self.n_resamples, (int, np.integer)
            ):
                raise TypeError(
                    f"{_ERROR_PREFIX}: n_resamples must be int, "
                    f"got {type(self.n_resamples).__name__}"
                )
            if self.n_resamples < 1:
                raise ValueError(
                    f"{_ERROR_PREFIX}: n_resamples must be >= 1, "
                    f"got {self.n_resamples}"
                )

        if self.method == "permutation":
            self._validate_scheme_and_seed()
            self._validate_counts()

    def _validate_scheme_and_seed(self) -> None:
        """Validate scheme and random_state, which a permutation test sets."""
        if self.scheme not in {"within_rater_shuffle", "pool_and_redistribute"}:
            raise ValueError(
                f"{_ERROR_PREFIX}: scheme must be 'within_rater_shuffle' or "
                f"'pool_and_redistribute', got {self.scheme!r}"
            )
        # bool is a subclass of int in Python (PEP 285), so True would pass as 1
        if isinstance(self.random_state, bool) or not isinstance(
            self.random_state, (int, np.integer)
        ):
            raise TypeError(
                f"{_ERROR_PREFIX}: random_state must be int, "
                f"got {type(self.random_state).__name__}"
            )

    def _validate_counts(self) -> None:
        """
        Validate a permutation test's counts, and that p_value follows from
        them.
        """
        counts = {
            "n_usable": self.n_usable,
            "n_at_or_above": self.n_at_or_above,
            "n_at_or_below": self.n_at_or_below,
        }
        for name, value in counts.items():
            # bool is a subclass of int in Python (PEP 285), so True would pass as 1
            if isinstance(value, bool) or not isinstance(value, (int, np.integer)):
                raise TypeError(
                    f"{_ERROR_PREFIX}: {name} must be int, "
                    f"got {type(value).__name__}"
                )
        if self.n_usable < 1:
            raise ValueError(
                f"{_ERROR_PREFIX}: n_usable must be >= 1, got {self.n_usable}"
            )
        if self.n_usable > self.n_resamples:
            raise ValueError(
                f"{_ERROR_PREFIX}: n_usable ({self.n_usable}) cannot exceed "
                f"n_resamples ({self.n_resamples})"
            )
        for name in ("n_at_or_above", "n_at_or_below"):
            if not 0 <= counts[name] <= self.n_usable:
                raise ValueError(
                    f"{_ERROR_PREFIX}: {name} must be in [0, n_usable="
                    f"{self.n_usable}], got {counts[name]}"
                )

        expected = self.compute_permutation_p_value(
            self.n_at_or_above, self.n_at_or_below, self.n_usable,
            self.alternative,
        )
        if not np.isclose(self.p_value, expected, rtol=0, atol=1e-12):
            raise ValueError(
                f"{_ERROR_PREFIX}: p_value ({self.p_value}) does not follow "
                f"from the counts: alternative={self.alternative!r} gives "
                f"{expected}"
            )

    # Public API ------------------------------------------------------------- #

    @staticmethod
    def compute_permutation_p_value(
        n_at_or_above: int, n_at_or_below: int, n_usable: int, alternative: str
    ) -> float:
        """
        Compute a permutation p-value.

        Parameters
        ----------
        n_at_or_above : int
            Permutations whose coefficient was at or above the observed one.
        n_at_or_below : int
            Permutations whose coefficient was at or below the observed one.
        n_usable : int
            Permutations whose coefficient was defined (not NaN).
        alternative : str
            "greater", "less" or "two-sided".

        Returns
        -------
        float
            "greater": (n_at_or_above + 1) / (n_usable + 1)
            "less": (n_at_or_below + 1) / (n_usable + 1)
            "two-sided": twice the smaller of the two, capped at 1

        The +1 counts the observed data as one of the arrangements, so the
        p-value is never zero. For permutations drawn at random, as here, it is
        valid but conservative (Phipson & Smyth 2010, Section 6), and it is
        what scipy.stats.permutation_test computes.

        Two-sided is twice the smaller one-sided p-value, capped at 1: Fisher's
        rule, which gives equal weight to departures in either direction
        (Kulinskaya 2008, Section 1), and scipy.stats.permutation_test's
        default. It reads each tail directly, so it does not assume the null
        distribution is centred on 0. When the null distribution is
        asymmetric, ``alternative="greater"`` or ``"less"`` gives the one-sided
        p-value instead.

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
        if alternative == "two-sided":
            return min(1.0, 2.0 * min(greater, less))
        raise ValueError(
            f"{_ERROR_PREFIX}: alternative must be 'two-sided', 'greater' or "
            f"'less', got {alternative!r}"
        )

    def __str__(self) -> str:
        """
        Human-readable summary of the hypothesis test result.

        Examples
        --------
        Parametric:
            H₀: Fleiss' κ = 0, z = 3.42, two-sided p = 0.000600 (method:
            parametric null, null variance: Fleiss, Nee & Landis (1979),
            Eq. 12), reject at α = 0.05
        Permutation, weighted:
            H₀: Cohen's κ (quadratic weights) = 0, two-sided p = 0.003000
            (method: permutation, 5000 permutations, within_rater_shuffle,
            seed 42), reject at α = 0.05. Two-sided p is twice the smaller
            one-sided p (Fisher's rule; Kulinskaya 2008)
        Permutation, a coefficient that is not 0 under independence:
            H₀: raters rate independently (Gwet's AC1 null mean 0.788),
            greater p = 0.304848 (method: permutation, 5000 permutations,
            within_rater_shuffle, seed 42), fail to reject at α = 0.05

        A permutation test's null is that raters rate independently. For
        the kappa family and alpha that means the coefficient is 0, so the
        line says "= 0". Gwet's AC1 and Brennan-Prediger are not 0 under
        independence, so for them the line states the null in words and
        gives the mean of the shuffles.
        """
        from .analyzer_results import result_class_for

        # The coefficient as every other result prints it, e.g. "Fleiss' κ",
        # with its weighting when it has one
        result_class = result_class_for(self.coefficient_name)
        tested = result_class.PRINTED_NAME
        if self.weights_type != "identity":
            tested += f" ({self.weights_type} weights)"

        # Format p-value: below 0.000001, print a bound instead
        if self.p_value < 0.000001:
            p_str = f"{self.alternative} p < 0.000001"
        else:
            p_str = f"{self.alternative} p = {self.p_value:.6f}"

        # Decision
        decision = "reject" if self.reject_null else "fail to reject"

        if self.method == "parametric_null":
            return (
                f"H₀: {tested} = 0, z = {self.z_statistic:.2f}, {p_str} "
                f"(method: parametric null, null variance: "
                f"{self.null_variance_reference}), "
                f"{decision} at α = {self.alpha}"
            )

        if self.n_usable < self.n_resamples:
            draws = f"{self.n_usable} of {self.n_resamples} permutations usable"
        else:
            draws = f"{self.n_resamples} permutations"
        note = (
            ". Two-sided p is twice the smaller one-sided p (Fisher's "
            "rule; Kulinskaya 2008)"
            if self.alternative == "two-sided" else ""
        )
        if result_class.CHANCE_MODEL in _NOT_ZERO_UNDER_INDEPENDENCE:
            null_mean = float(np.nanmean(self.null_distribution))
            hypothesis = (
                f"H₀: raters rate independently ({tested} null mean "
                f"{null_mean:.3f})"
            )
        else:
            hypothesis = f"H₀: {tested} = 0"
        return (
            f"{hypothesis}, {p_str} (method: permutation, {draws}, "
            f"{self.scheme}, seed {self.random_state}), "
            f"{decision} at α = {self.alpha}{note}"
        )

    def summary(self) -> dict:
        """
        Return a plain-type summary of the hypothesis test result.

        Returns
        -------
        dict
            Every field but null_distribution, under its own name. The
            fields of the method that did not run are None.
        """

        def as_int(value):
            return None if value is None else int(value)

        def as_float(value):
            return None if value is None else float(value)

        from .panel_result import _package_version

        return {
            "_package_version": _package_version(),
            "coefficient_name": self.coefficient_name,
            "weights_type": self.weights_type,
            "weight_matrix": self.weight_matrix,
            "point_estimate": float(self.point_estimate),
            "method": self.method,
            "alternative": self.alternative,
            "p_value": float(self.p_value),
            "alpha": float(self.alpha),
            "reject_null": self.reject_null,
            "z_statistic": as_float(self.z_statistic),
            "null_variance": as_float(self.null_variance),
            "null_variance_reference": self.null_variance_reference,
            "n_resamples": as_int(self.n_resamples),
            "scheme": self.scheme,
            "random_state": as_int(self.random_state),
            "n_usable": as_int(self.n_usable),
            "n_at_or_above": as_int(self.n_at_or_above),
            "n_at_or_below": as_int(self.n_at_or_below),
        }
