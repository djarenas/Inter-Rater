"""Analyzer for Brennan-Prediger's coefficient."""

from __future__ import annotations

from typing import TYPE_CHECKING

from .agreement_functions.group_agreement import (
    chance_brennan_prediger,
    observed_agreement,
)
from .group_analyzer import GroupAnalyzer
from ..intermediates.estimator_parts import EstimatorInput, NijMatrix
from ..intermediates.not_computed import NotComputed
from ..intermediates.results import AgreementParts
from ..intermediates.results.analyzer_results.brennan_prediger_result import (
    KAPPA_MAX_NOT_COMPUTED,
)

if TYPE_CHECKING:
    from ..data_objects.ratings import Ratings
    from ..intermediates.results import HypothesisTestResult, BrennanPredigerResult
    from ..intermediates.data_profiles import BalanceProfile, RaterProfile
    from ..intermediates.estimator_parts import Weights
    from .configs import BrennanPredigerConfig

_ERROR_PREFIX = "[BrennanPredigerAnalyzer] Error"


class BrennanPredigerAnalyzer(GroupAnalyzer):
    """
    I am the analyzer for Brennan-Prediger's coefficient.

    Brennan and Prediger (1981) defined chance agreement as a uniform guess
    among K categories: Pe = 1/K. The chance term does not depend on how the
    raters used the categories, unlike Fleiss' kappa (pooled category
    proportions) and Gwet's AC1 (category heterogeneity).

    The weighted form (as in Gwet's irrCAC 1.4, ``bp.coeff.raw``) replaces
    1/K with sum(W) / K^2, where W is the weight matrix. For identity
    weights sum(I) = K, so Pe = K/K^2 = 1/K; the unweighted coefficient is
    the special case.

    The package does not implement a parametric null for Brennan-Prediger, so
    confidence intervals use bootstrap (percentile or BCa) and hypothesis
    tests use permutation only.

    I check that the config is a BrennanPredigerConfig. I supply the
    coefficient (``_estimate_from_input``) and my result (``_result``);
    Analyzer does the bootstrap and the permutation test.

    Attributes
    ----------
    ratings : Ratings
        The validated ratings data (from Analyzer).
    balance_profile : BalanceProfile
        Describes the balance structure of the data (from Analyzer).
    rater_profile : RaterProfile
        Computed from ratings: who the raters are, how much each
        rated, how much each pair overlapped.
    weights : Weights | None
        The weights object (from Analyzer).
    estimator_input : EstimatorInput
        What my coefficient is computed from (from Analyzer).
    config : BrennanPredigerConfig
        The analysis configuration for Brennan-Prediger.

    References
    ----------
    Brennan, R. L., & Prediger, D. J. (1981). Coefficient kappa: Some
        uses, misuses, and alternatives. Educational and Psychological
        Measurement, 41(3), 687-699.
    """

    # Has a weighted form: Analyzer reads the weights from the semantics
    _ACCEPTS_WEIGHTS = True

    # Label in hypothesis test results
    _COEFFICIENT_KEY = "brennan_prediger"

    # Attribute declarations

    # Inherited from parent class Analyzer
    ratings: Ratings
    balance_profile: BalanceProfile
    rater_profile: RaterProfile
    weights: Weights | None
    estimator_input: EstimatorInput
    # Checked at this level
    config: BrennanPredigerConfig

    # Constructors ----------------------------------------------------------- #

    def __init__(self, ratings: Ratings, config: BrennanPredigerConfig) -> None:
        """
        Run the parent's checks, then check the config type.

        Parameters
        ----------
        ratings : Ratings
            The ratings data to analyze.
        config : BrennanPredigerConfig
            The analysis configuration for Brennan-Prediger.

        Raises
        ------
        TypeError
            If ratings is not a Ratings object, or config is not
            BrennanPredigerConfig.
        ValueError
            If config.balanced_data_only=True but data is unbalanced.
        """
        # Call parent __init__ (validates ratings and config, computes
        # BalanceProfile, validates group config and balance constraint)
        try:
            super().__init__(ratings, config)
        except (TypeError, ValueError) as e:
            raise type(e)(f"{_ERROR_PREFIX}: {str(e)}") from e

        # Validate config is BrennanPredigerConfig
        self._validate_bp_config()

    # Public API ------------------------------------------------------------- #

    def hypothesis_test(self) -> HypothesisTestResult:
        """
        Test H₀: raters rate independently, by permutation
        (``_permutation_test``).

        Brennan-Prediger is not 0 under that null, so the printed result
        states the null in words and gives the mean of the shuffles. The
        package does not implement a parametric null for Brennan-Prediger.
        """
        return self._permutation_test()

    # Private helpers -------------------------------------------------------- #

    def _validate_bp_config(self) -> None:
        """
        Validate that self.config is a BrennanPredigerConfig.

        Raises
        ------
        TypeError
            If config is not BrennanPredigerConfig.
        """
        from .configs import BrennanPredigerConfig

        if not isinstance(self.config, BrennanPredigerConfig):
            raise TypeError(
                f"{_ERROR_PREFIX}: config must be BrennanPredigerConfig, "
                f"got {type(self.config).__name__}"
            )

    def _estimate_from_input(self, data: EstimatorInput) -> float:
        """
        Brennan-Prediger's coefficient from an EstimatorInput.

        The only coefficient-specific step in my resampling.
        """
        from .agreement_functions.group_agreement import brennan_prediger

        return brennan_prediger(data)

    def _agreement_parts(self, nij: NijMatrix) -> AgreementParts:
        """
        Return an object holding Po and Pe, on the same data
        the point estimate was computed from. This object allows the
        result object to check it can rebuild its point estimate.
        """
        return AgreementParts(
            observed=observed_agreement(nij, self.weights),
            chance=chance_brennan_prediger(nij, self.weights),
            kind="agreement",
            # Declared weights label the result, identity included
            weighted=self.weights is not None,
        )

    def _result(self, point: float, ci) -> BrennanPredigerResult:
        """
        My result: the point and interval ``estimate()`` (or a
        permutation analysis) computed, with my parts, ceiling and profiles.
        """
        from ..intermediates.results import BrennanPredigerResult

        return BrennanPredigerResult(
            point_estimate=point,
            confidence_interval=ci,
            balance_profile=self.balance_profile,
            rater_profile=self.rater_profile,
            parts=self._agreement_parts(self.estimator_input.nij),
            kappa_max=NotComputed(reason=KAPPA_MAX_NOT_COMPUTED),
            agreement_profile=self._agreement_profile(),
            ci_method=self.config.ci_method,
            weights_type=self._weights_kind(),
            weight_matrix=self._weight_matrix(),
            random_state=self.config.random_state,
        )
