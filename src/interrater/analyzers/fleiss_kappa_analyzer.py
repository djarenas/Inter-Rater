"""Analyzer for Fleiss' kappa coefficient."""

from __future__ import annotations

import numpy as np

from .group_analyzer import GroupAnalyzer

from ..data_objects.ratings import Ratings
from ..intermediates.results import FleissKappaResult, HypothesisTestResult
from ..intermediates.results.ci_results import ParametricCIResult
from .configs import FleissKappaConfig
from .variance_functions import NullVariance

from .agreement_functions.group_agreement import (
    category_proportions,
    chance_fleiss,
    fleiss_kappa,
    observed_agreement,
)
from ..intermediates.estimator_parts import EstimatorInput, NijMatrix, Weights
from ..intermediates.data_profiles import BalanceProfile, RaterProfile
from ..intermediates.not_computed import NotComputed
from ..intermediates.results import AgreementParts
from ..intermediates.results.analyzer_results.fleiss_kappa_result import (
    KAPPA_MAX_NOT_COMPUTED,
)

_ERROR_PREFIX = "[FleissKappaAnalyzer] Error"


class FleissKappaAnalyzer(GroupAnalyzer):
    """
    I am the analyzer for Fleiss' kappa, the multi-rater agreement
    coefficient. It reads how many raters chose each category for each
    subject, not who chose it, and has a weighted form.

    I check that the config is a FleissKappaConfig and that parametric_null
    is asked for only on balanced, unweighted data. I supply the coefficient
    (``_estimate_from_input``), my result (``_result``), and the parametric
    null interval and test (Fleiss, Nee & Landis 1979). Analyzer does the
    bootstrap and the permutation test.

    Attributes
    ----------
    ratings : Ratings
        The ratings data (from Analyzer).
    balance_profile : BalanceProfile
        Describes the data structure (from Analyzer).
    rater_profile : RaterProfile
        Computed from ratings: who the raters are, how much each
        rated, how much each pair overlapped.
    config : FleissKappaConfig
        The analysis configuration for Fleiss' kappa.
    weights : Weights | None
        The weights object (from Analyzer).
    estimator_input : EstimatorInput
        What my coefficient is computed from (from Analyzer).
    is_exact : bool
        Whether every subject has the same number of raters. Fleiss' kappa is
        exact then; on unbalanced data it is an approximation (and the result
        object explicitly states it).

    References
    ----------
    Fleiss, J. L., Nee, J. C. M., & Landis, J. R. (1979). Large sample
        variance of kappa in the case of different sets of raters.
        Psychological Bulletin, 86(5), 974-977.
    """

    # Has a weighted form: Analyzer reads the weights from the semantics
    _ACCEPTS_WEIGHTS = True

    # Label in hypothesis test results
    _COEFFICIENT_KEY = "fleiss_kappa"

    # Attribute declarations

    # Inherited from parent class Analyzer
    ratings: Ratings
    balance_profile: BalanceProfile
    rater_profile: RaterProfile
    weights: Weights | None
    estimator_input: EstimatorInput
    # Checked at this level
    config: FleissKappaConfig
    # Populated at this level
    is_exact: bool

    # Constructors ----------------------------------------------------------- #

    def __init__(self, ratings: Ratings, config: FleissKappaConfig) -> None:
        """
        Run the parent's checks, then check the config type and
        parametric_null.

        Parameters
        ----------
        ratings : Ratings
            The ratings data to analyze.
        config : FleissKappaConfig
            The analysis configuration for Fleiss' kappa.

        Raises
        ------
        TypeError
            If ratings is not a Ratings object, or config is not
            FleissKappaConfig.
        ValueError
            If config.balanced_data_only=True but data is not balanced, or
            parametric_null is asked for on unbalanced or weighted data.
        """
        # Call parent __init__ (validates group config; Analyzer builds the Weights)
        # Wrap to propagate errors with FleissKappaAnalyzer context
        try:
            super().__init__(ratings, config)
        except (TypeError, ValueError) as e:
            raise type(e)(f"{_ERROR_PREFIX}: {str(e)}") from e

        # Validate config type and compute is_exact flag
        self._validate_fleiss_config()
        self.is_exact = self.balance_profile.is_balanced
        self._refuse_parametric_null_if_invalid(allow_weights=False)

    # Public API ------------------------------------------------------------- #

    def hypothesis_test(self) -> HypothesisTestResult:
        """
        Test H₀: κ = 0 by the method in config.hypothesis_test_config:
        "parametric_null" (``_parametric_null_test``) or "permutation"
        (``_permutation_test``).
        """
        if self._hypothesis_test_config().method == "parametric_null":
            return self._parametric_null_test()
        return self._permutation_test()

    def _parametric_null_test(self) -> HypothesisTestResult:
        """
        Test H₀: κ = 0 with the Fleiss, Nee & Landis (1979) null variance
        (Eq. 12) and the bias correction of Eq. 17.

        FNL's bias term approximates E[chi-square] by N - 1, which overstates
        the bias for small N, so this test can reject slightly more often
        than alpha. The permutation test does not rely on it.
        """
        from ..intermediates.results import HypothesisTestResult
        from .variance_functions import (
            FLEISS_NULL_VARIANCE_REFERENCE,
            fleiss_null_variance,
        )

        ht_config = self._hypothesis_test_config()
        nij = self.estimator_input.nij
        point = fleiss_kappa(self.estimator_input)
        self._refuse_undefined_point(point)
        pj = category_proportions(nij)

        n_subjects = nij.n_subjects
        # Balanced: _refuse_parametric_null_if_invalid refused anything else
        n_raters = int(nij.n_per_subject[0])

        # Fleiss, Nee & Landis (1979), Psychological Bulletin 86(5), Eq. 12
        var_null = fleiss_null_variance(pj, n_subjects, n_raters)
        se_null = np.sqrt(var_null)

        # Bias correction from Fleiss, Nee & Landis (1979) Eq. 17:
        # Kappa is slightly negatively biased by -1/(N(n-1)).
        # Adding 1/(N(n-1)) to the observed kappa before computing z
        # corrects for this bias.
        bias_correction = 1.0 / (n_subjects * (n_raters - 1))
        z = (point + bias_correction) / se_null

        p_value = self._parametric_p_value(z, ht_config.alternative)

        return HypothesisTestResult(
            coefficient_name=self._COEFFICIENT_KEY,
            weights_type=self._weights_kind(),
            weight_matrix=self._weight_matrix(),
            point_estimate=point,
            method="parametric_null",
            alternative=ht_config.alternative,
            p_value=p_value,
            alpha=ht_config.alpha,
            reject_null=self._reject_null(p_value, ht_config.alpha),
            z_statistic=z,
            null_variance=var_null,
            null_variance_reference=FLEISS_NULL_VARIANCE_REFERENCE,
            # A parametric test draws no permutations
            null_distribution=None,
            n_resamples=None,
            scheme=None,
            random_state=None,
            n_usable=None,
            n_at_or_above=None,
            n_at_or_below=None,
        )

    # Private helpers -------------------------------------------------------- #

    def _validate_fleiss_config(self) -> None:
        """
        Validate that self.config is a FleissKappaConfig.

        Raises
        ------
        TypeError
            If config is not FleissKappaConfig.
        """
        if not isinstance(self.config, FleissKappaConfig):
            raise TypeError(
                f"{_ERROR_PREFIX}: config must be FleissKappaConfig, "
                f"got {type(self.config).__name__}"
            )

    def _estimate_from_input(self, data: EstimatorInput) -> float:
        """
        Fleiss' kappa from an EstimatorInput.

        The only coefficient-specific step in my resampling.
        """
        return fleiss_kappa(data)

    def _agreement_parts(self, nij: NijMatrix) -> AgreementParts:
        """
        Return an object holding Po and Pe, on the same data
        the point estimate was computed from. This object allows the
        result object to check it can rebuild its point estimate.
        """
        return AgreementParts(
            observed=observed_agreement(nij, self.weights),
            chance=chance_fleiss(nij, self.weights),
            kind="agreement",
            # Declared weights label the result, identity included
            weighted=self.weights is not None,
        )

    def _null_variance(self) -> NullVariance:
        """
        Fleiss, Nee & Landis (1979): the variance of Eq. 12 and the mean
        -1/(N(n-1)) of Eq. 17. For balanced data, which the parametric null
        tester checks.
        """
        from .variance_functions import (
            FLEISS_NULL_VARIANCE_REFERENCE,
            fleiss_null_variance,
        )

        nij = self.estimator_input.nij
        n_subjects = nij.n_subjects
        n_raters = int(nij.n_per_subject[0])
        return NullVariance(
            variance=fleiss_null_variance(
                category_proportions(nij), n_subjects, n_raters
            ),
            mean=-1.0 / (n_subjects * (n_raters - 1)),
            reference=FLEISS_NULL_VARIANCE_REFERENCE,
        )

    def _parametric_null_interval(self, point: float) -> ParametricCIResult:
        """
        The interval from the Fleiss, Nee & Landis (1979) null variance
        (Eq. 12), for ``ci_method="parametric_null"``: no bootstrap, so no
        draws.

        The half-width comes from the variance of kappa under H₀: kappa = 0,
        so the interval is centered on the observed estimate but scaled as
        though the estimate were zero. The returned ParametricCIResult says
        so whenever it is printed; see its docstring for why that matters.
        """
        from scipy import stats
        from .variance_functions import (
            FLEISS_NULL_VARIANCE_REFERENCE,
            fleiss_null_variance,
        )

        nij = self.estimator_input.nij
        n_subjects = nij.n_subjects
        # Balanced: _refuse_parametric_null_if_invalid refused anything else
        n_raters = int(nij.n_per_subject[0])

        var_null = fleiss_null_variance(
            category_proportions(nij), n_subjects, n_raters
        )
        se_null = np.sqrt(var_null)
        z_crit = stats.norm.ppf(1.0 - self.config.alpha / 2.0)

        lower = point - z_crit * se_null
        upper = point + z_crit * se_null
        return ParametricCIResult(
            lower=lower,
            upper=upper,
            alpha=self.config.alpha,
            method_intended="parametric_null",
            # No method ran when the formula gave no bounds (a NaN variance)
            method_used=(
                "parametric_null"
                if np.isfinite(lower) and np.isfinite(upper) else None
            ),
            variance_source="null",
            variance_reference=FLEISS_NULL_VARIANCE_REFERENCE,
        )

    def _result(self, point: float, ci) -> FleissKappaResult:
        """
        My result: the point and interval ``estimate()`` (or a
        permutation analysis) computed, with my parts, ceiling and profiles.
        """
        return FleissKappaResult(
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
            # A parametric interval uses no random numbers, which results
            # in no seed to record
            random_state=(
                None if self.config.ci_method == "parametric_null"
                else self.config.random_state
            ),
        )
