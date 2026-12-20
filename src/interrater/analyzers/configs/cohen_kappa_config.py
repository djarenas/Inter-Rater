"""Configuration for Cohen's kappa analysis."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, ClassVar

from .individual_marginal_config import IndividualMarginalConfig

if TYPE_CHECKING:
    from .hypothesis_test_configs import HypothesisTestConfig
    from .convergence_test_config import ConvergenceTestConfig
    from ...injectors.configs import InjectorConfig

_ERROR_PREFIX = "[CohenKappaConfig] Error"


@dataclass(frozen=True, kw_only=True)
class CohenKappaConfig(IndividualMarginalConfig):
    """
    I am the configuration for Cohen's kappa analysis.

    Cohen's kappa (Cohen 1960) measures agreement between exactly two raters
    on categorical data, correcting for chance using each rater's individual
    marginal distribution. Unlike Scott's pi or Fleiss' kappa, which pool
    marginals across raters, Cohen's kappa preserves rater identity.

    I support weighting for ordinal data (Cohen 1968). When the semantics of
    the ratings declares ordered categories ("linear" or "quadratic") or a
    weight matrix, disagreements between adjacent categories are penalized
    less than disagreements between distant ones. Unordered categories give
    the unweighted form, which treats all disagreements equally.

    Cohen's kappa has a known asymptotic null variance (Fleiss, Cohen &
    Everitt 1969), so ci_method="parametric_null" is available here.

    References
    ----------
    Cohen, J. (1960). A coefficient of agreement for nominal scales.
        Educational and Psychological Measurement, 20(1), 37-46.
    Cohen, J. (1968). Weighted kappa: Nominal scale agreement with provision
        for scaled disagreement or partial credit. Psychological Bulletin,
        70(4), 213-220.
    Fleiss, J. L., Cohen, J., & Everitt, B. S. (1969). Large sample
        standard errors of kappa and weighted kappa. Psychological
        Bulletin, 72(5), 323-327.

    Attributes
    ----------
    balanced_data_only : bool, default True
        Must be True. The field exists so that every coefficient config
        accepts the same keys, and a config moved here from Fleiss' kappa
        is told why False does not apply instead of failing on an unknown
        key. Cohen's kappa is always computed on the subjects both raters
        rated, which is exact, so there is no approximation to allow.
    (all other fields inherited from IndividualMarginalConfig and parents)
    """

    # The coefficient I configure; my hypothesis test is for it
    COEFFICIENT_NAME: ClassVar[str] = "cohen_kappa"

    # Attribute declarations

    # Inherited from parent class AnalyzerConfig
    n_resamples: int
    alpha: float
    random_state: int
    ci_method: str
    convergence_test_config: ConvergenceTestConfig | None
    hypothesis_test_config: HypothesisTestConfig | None
    injection: tuple[InjectorConfig, ...] | None
    # Inherited from parent class IndividualMarginalConfig
    rater_jackknife: bool
    # Populated at this level, with a different default
    balanced_data_only: bool = True

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate Cohen's kappa configuration."""

        # Call validation by parent classes
        try:
            super().__post_init__()
        except (ValueError, TypeError) as exc:
            raise type(exc)(f"{_ERROR_PREFIX}: {exc}") from exc

        if not isinstance(self.balanced_data_only, bool):
            raise TypeError(
                f"{_ERROR_PREFIX}: balanced_data_only must be bool, "
                f"got {type(self.balanced_data_only).__name__}"
            )

        if not self.balanced_data_only:
            raise ValueError(
                f"{_ERROR_PREFIX}: balanced_data_only: false is not available "
                f"for Cohen's kappa. It is always computed on the subjects both "
                f"raters rated, which is exact, so there is no approximation "
                f"to allow. Set it to true or remove the line."
            )

        # Cohen has a published closed-form null variance (Fleiss, Cohen &
        # Everitt 1969), so parametric_null is permitted here, and warned
        # about, since that variance is the right one for a test and the
        # wrong one for an interval. Called last, and from here rather than
        # from the base class; see AnalyzerConfig._warn_parametric_null.
        if self.ci_method == "parametric_null":
            self._warn_parametric_null()

    # Public API ------------------------------------------------------------- #

    def summary(self) -> dict:
        """
        Return configuration, with balanced_data_only as the group configs
        report it.
        """
        result = super().summary()
        result["balanced_data_only"] = self.balanced_data_only
        return result
