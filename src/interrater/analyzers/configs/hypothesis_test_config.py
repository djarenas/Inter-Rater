"""Configuration for hypothesis testing."""

from __future__ import annotations

from dataclasses import dataclass, field

_ERROR_PREFIX = "[HypothesisTestConfig] Error"

_VALID_METHODS = {"permutation", "parametric_null"}
_VALID_SCHEMES = {"within_rater_shuffle", "pool_and_redistribute"}
_VALID_ALTERNATIVES = {"two-sided", "greater", "less"}


@dataclass(frozen=True, kw_only=True)
class HypothesisTestConfig:
    """
    I am the configuration for hypothesis testing against H₀: raters rate
    independently. For the kappa family and alpha that is coefficient = 0.

    I define the method, permutation scheme, and parameters for hypothesis
    testing. I am stored as an optional attribute on AnalyzerConfig and read
    by the analyzer's hypothesis_test().

    Two methods are supported:
    - "permutation": build the null distribution by shuffling ratings. The
      scheme controls how they are shuffled.
    - "parametric_null": use an analytical null variance (e.g. Fleiss, Nee &
      Landis 1979, Eq. 12 for Fleiss' kappa). Only Fleiss, Scott and Cohen have one.

    Two permutation schemes are supported (only used when method="permutation"):
    - "within_rater_shuffle": shuffle each rater's answers across subjects. Preserves
      each rater's marginal distribution. Tests: "Do raters agree more than
      expected given their individual biases?"
    - "pool_and_redistribute": pool all ratings and redistribute randomly.
      Preserves global category proportions only. Tests: "Is there ANY
      structure in the data?"

    "within_subject" was removed in 2.1.0. Shuffling ratings within each
    subject keeps every subject's set of ratings, and with it the agreement.
    For the group coefficients its null distribution sits at the observed
    value; for Cohen, Conger and Light it sits near the pooled coefficient.
    Either way it cannot test H₀: coefficient = 0.

    Three alternatives are supported, for both methods:
    - "greater" (default): agreement is above chance, the question a test of
      agreement usually asks.
    - "two-sided": agreement differs from chance, above or below.
      Below-chance agreement is a real finding (e.g. raters who read a scale
      backwards, or swap two labels).
    - "less": agreement is below chance.

    Attributes
    ----------
    method : str, default "permutation"
        The hypothesis testing method ("permutation" or "parametric_null").
    scheme : str, default "within_rater_shuffle"
        The permutation scheme (only used when method="permutation").
    alternative : str, default "greater"
        "two-sided", "greater" or "less".
    n_resamples : int, default 5000
        Number of permutations to generate (only used when method="permutation").
        The same name as the analyzer config's bootstrap draw count; the two
        are set separately.
    alpha : float, default 0.05
        The significance level for the test.
    random_state : int, default 42
        Random seed for reproducibility of permutation tests.
    n_permutations : None, default None
        Renamed n_resamples in 2.2.0. Kept as a field only so that a call or a
        config that still sets it is told the new name, instead of failing on
        an unknown argument. Any value is refused.
    """

    # Attribute declarations
    # Populated at this level
    method: str = "permutation"
    scheme: str = "within_rater_shuffle"
    alternative: str = "greater"
    n_resamples: int = 5000
    alpha: float = 0.05
    random_state: int = 42

    # Renamed n_resamples in 2.2.0; any value is refused with the new name
    n_permutations: None = field(default=None, repr=False, compare=False)

    def __post_init__(self) -> None:
        """Validate hypothesis test configuration."""
        if self.n_permutations is not None:
            raise TypeError(
                f"{_ERROR_PREFIX}: n_permutations was renamed n_resamples in "
                f"2.2.0, the name every draw count in the package uses. Write "
                f"n_resamples: {self.n_permutations} under hypothesis_test."
            )
        for name in ("method", "scheme", "alternative"):
            if not isinstance(getattr(self, name), str):
                raise TypeError(
                    f"{_ERROR_PREFIX}: {name} must be a string, "
                    f"got {type(getattr(self, name)).__name__}"
                )

        if self.method not in _VALID_METHODS:
            raise ValueError(
                f"{_ERROR_PREFIX}: method must be one of {_VALID_METHODS}, "
                f"got '{self.method}'."
            )

        # Validate scheme (only meaningful for permutation, but always validated)
        if self.scheme == "within_subject":
            raise ValueError(
                f"{_ERROR_PREFIX}: scheme='within_subject' was removed in "
                f"2.1.0. It shuffles ratings within each subject, which keeps "
                f"the agreement, so it cannot test H₀: coefficient = 0. "
                f"Use scheme='within_rater_shuffle'."
            )
        if self.scheme not in _VALID_SCHEMES:
            raise ValueError(
                f"{_ERROR_PREFIX}: scheme must be one of {_VALID_SCHEMES}, "
                f"got '{self.scheme}'."
            )

        if self.alternative not in _VALID_ALTERNATIVES:
            raise ValueError(
                f"{_ERROR_PREFIX}: alternative must be one of "
                f"{sorted(_VALID_ALTERNATIVES)}, got '{self.alternative}'."
            )

        # bool is a subclass of int (PEP 285, Python 2.3), so True would pass
        # as 1. Refuse it explicitly.
        for name in ("n_resamples", "random_state", "alpha"):
            if isinstance(getattr(self, name), bool):
                raise TypeError(
                    f"{_ERROR_PREFIX}: {name} cannot be bool, "
                    f"got {type(getattr(self, name)).__name__}"
                )

        # Validate n_resamples
        if not isinstance(self.n_resamples, int):
            raise TypeError(
                f"{_ERROR_PREFIX}: n_resamples must be int, "
                f"got {type(self.n_resamples).__name__}"
            )
        if self.n_resamples < 1:
            raise ValueError(
                f"{_ERROR_PREFIX}: n_resamples must be >= 1, "
                f"got {self.n_resamples}"
            )

        # Validate alpha
        if not isinstance(self.alpha, (int, float)):
            raise TypeError(
                f"{_ERROR_PREFIX}: alpha must be float, "
                f"got {type(self.alpha).__name__}"
            )
        if not (0 < self.alpha < 1):
            raise ValueError(
                f"{_ERROR_PREFIX}: alpha must be in (0, 1), "
                f"got {self.alpha}"
            )

        # Validate random_state
        if not isinstance(self.random_state, int):
            raise TypeError(
                f"{_ERROR_PREFIX}: random_state must be an integer, "
                f"got {type(self.random_state).__name__}."
            )
        if self.random_state < 0:
            raise ValueError(
                f"{_ERROR_PREFIX}: random_state must be non-negative, got "
                f"{self.random_state}. NumPy's random generator takes seeds of "
                f"0 or more."
            )

    # Public API ------------------------------------------------------------- #

    def summary(self) -> dict:
        """Return configuration for audit trail."""
        return {
            "method": self.method,
            "scheme": self.scheme,
            "alternative": self.alternative,
            "n_resamples": self.n_resamples,
            "alpha": self.alpha,
            "random_state": self.random_state,
        }
