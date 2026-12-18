"""Base analyzer for inter-rater agreement coefficients."""

from __future__ import annotations

from abc import ABC, abstractmethod
from functools import cached_property
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from ..data_objects.ratings import Ratings
    from ..intermediates.estimator_parts import EstimatorInput, Weights
    from ..intermediates import PanelResult
    from ..intermediates.results import HypothesisTestResult
    from ..intermediates.data_profiles import BalanceProfile, RaterProfile
    from .configs.analyzer_config import AnalyzerConfig

_ERROR_PREFIX = "[Analyzer] Error"


class Analyzer(ABC):
    """
    I am the abstract base for all inter-rater agreement analyzers.

    Every analyzer takes Ratings and a Config, validates both, computes a
    BalanceProfile that describes the data structure, and provides an
    estimate() method that returns a PanelResult.

    As the base class, I am responsible for:
    - Storing valid Ratings and Config objects
    - Applying the injection pipeline (if config.injection is set),
      which adds synthetic raters to Ratings before any analysis
    - Computing BalanceProfile (relevant for most coefficients)
    - Building the EstimatorInput (array, K, weights) that every estimate
      and every resample is computed from
    - Providing the public estimate() interface
    - Delegating to subclasses for coefficient-specific logic

    Subclasses override __init__: they use my constructor (calls
    super().__init__() first) and add their own validation (e.g.,
    GroupAnalyzer checks balanced_data_only, FleissKappaAnalyzer checks its
    config type).

    Attributes
    ----------
    ratings : Ratings
        The validated ratings data, after any injection.
    config : AnalyzerConfig
        The analysis configuration (FleissKappaConfig, etc.).
        Defines bootstrap resamples, confidence level, CI method, hypothesis
        test and injection. Weights come from the semantics, not from here.
    balance_profile : BalanceProfile
        Computed from ratings. Describes how subjects were rated
        (constant n per subject, distribution of subjects by rater count, etc.).
        Stored here for access by all analyzers and included in results.
    rater_profile : RaterProfile
        Computed from ratings: who the raters are, how much each
        rated, how much each pair overlapped.
    weights : Weights | None
        From the semantics, for a coefficient with a weighted form. None
        for unordered categories, and always None for a coefficient without
        a weighted form.
    estimator_input : EstimatorInput
        The ratings array, K from the semantics, and the weights. What the
        coefficient is computed from, and what every resample is drawn from.
    """

    # Attribute declarations

    # Populated at this level
    ratings: Ratings
    config: AnalyzerConfig
    balance_profile: BalanceProfile
    rater_profile: RaterProfile
    weights: Weights | None
    estimator_input: EstimatorInput

    def __init__(self, ratings: Ratings, config: AnalyzerConfig) -> None:
        """
        Validate the inputs, apply the injection, and build the profiles,
        the weights and the EstimatorInput.

        Parameters
        ----------
        ratings : Ratings
            The ratings data to analyze.
        config : AnalyzerConfig
            The analysis configuration.

        Raises
        ------
        TypeError
            If ratings is not a Ratings object or config is not AnalyzerConfig.
        ValueError
            If config is None.
        """
        from ..data_objects.ratings import Ratings as RatingsBase
        from .configs import AnalyzerConfig as AnalyzerConfigClass

        # Validate ratings type
        if not isinstance(ratings, RatingsBase):
            raise TypeError(
                f"{_ERROR_PREFIX}: ratings must be a Ratings object, "
                f"got {type(ratings).__name__}"
            )

        # Validate config is not None
        if config is None:
            raise ValueError(f"{_ERROR_PREFIX}: config cannot be None")

        # Validate config type
        if not isinstance(config, AnalyzerConfigClass):
            raise TypeError(
                f"{_ERROR_PREFIX}: config must be an AnalyzerConfig, "
                f"got {type(config).__name__}"
            )

        # Store inputs
        self.ratings = ratings
        self.config = config

        # Apply injection pipeline (before BalanceProfile)
        self.apply_injection()

        # Compute the profiles from the (possibly injected) ratings
        from ..intermediates.data_profiles import BalanceProfile, RaterProfile

        self.balance_profile = BalanceProfile.build_from_ratings(self.ratings)
        self.rater_profile = RaterProfile.build_from_ratings(self.ratings)

        # K and weights travel with the array from here on
        from ..intermediates.estimator_parts import EstimatorInput, Weights

        self.weights = (
            Weights.build_from_categories(self.ratings.semantics.categories)
            if self._ACCEPTS_WEIGHTS else None
        )
        self.estimator_input = EstimatorInput(
            category_index=self.ratings.category_index,
            n_categories=self.ratings.semantics.n_categories,
            weights=self.weights, subject_ids=None,
        )

        # The hypothesis tester checks its data now, so a test that cannot
        # run on these ratings is refused before anything is computed
        from .hypothesis_testers import HypothesisTester

        ht_config = self.config.hypothesis_test_config
        self._tester = (
            None if ht_config is None
            else HypothesisTester.build(self, ht_config)
        )

    # Public API ------------------------------------------------------------- #

    def estimate(self) -> PanelResult:
        """
        Compute the agreement coefficient and return the result.

        The same three steps for every coefficient, so they are written once
        here: the point from the ratings, the interval (bootstrap, or the
        null variance for ``parametric_null``), then the coefficient's own
        result. Each analyzer supplies only what differs: the coefficient
        (``_estimate_from_input``), its result (``_result``), and, where it
        has one, its null variance (``_parametric_null_interval``).

        Returns
        -------
        PanelResult
            Subclass-specific result (FleissKappaResult, CohenKappaResult, etc.)
            holding point estimate, confidence interval, and relevant metadata.
        """
        point = self._estimate_from_input(self.estimator_input)
        self._refuse_undefined_point(point)

        if self.config.ci_method == "parametric_null":
            ci = self._parametric_null_interval(point)
        else:
            ci = self._compute_ci(
                self._bootstrap_draws, point, self._jackknife_estimates
            )

        return self._result(point, ci)

    def hypothesis_test(self) -> HypothesisTestResult:
        """
        Run the test in ``config.hypothesis_test_config``.

        The tester, built in my constructor from the config's
        tester_method, does the work; see analyzers/hypothesis_testers/.

        Raises
        ------
        ValueError
            If config.hypothesis_test_config is None.
        """
        if self._tester is None:
            raise ValueError(
                f"[{type(self).__name__}] Error: hypothesis_test_config is "
                f"None. Set hypothesis_test in your config to use hypothesis "
                f"testing."
            )
        return self._tester.run()

    def apply_injection(self) -> None:
        """
        Apply the injection pipeline from config to the ratings.

        Iterate through each injection step in ``self.config.injection``,
        instantiate the corresponding injector, and call ``inject()`` to
        produce a new Ratings with synthetic raters appended. Each step
        chains: the output Ratings of one step becomes the input to the
        next. The new Ratings validates itself through its own constructor.

        Replaces ``self.ratings``. Does nothing if
        ``self.config.injection`` is None.

        Called automatically in ``__init__`` before BalanceProfile is built,
        so all downstream computation sees the injected data.
        """
        if self.config.injection is None:
            return

        from ..injectors.registry import get_injector_class

        for position, step in enumerate(self.config.injection):
            try:
                injector_cls = get_injector_class(step)
                injector = injector_cls(self.ratings, step, step_position=position)
                self.ratings = injector.inject()
            except Exception as e:
                raise type(e)(
                    f"{_ERROR_PREFIX} in apply_injection: "
                    f"injection step {type(step).__name__} failed: {e}"
                ) from e

    def _refuse_undefined_point(self, point: float) -> None:
        """
        Stop when the coefficient itself is undefined on these ratings.

        A NaN point would otherwise reach the result, with an interval that
        has no draws. The usual cause is every rating in one category: chance
        agreement is then complete and a kappa-type coefficient divides 0 by
        0. Gwet's AC1 and Brennan-Prediger are defined there (both give 1).
        """
        if np.isfinite(point):
            return
        prefix = f"[{type(self).__name__}] Error"
        codes = self.estimator_input.category_index
        used = np.unique(codes[codes >= 0])
        if used.size == 1:
            name = self.ratings.semantics.categories.names[int(used[0])]
            raise ValueError(
                f"{prefix}: the coefficient is undefined on these ratings: "
                f"every rating is in one category ({name!r}), so agreement by "
                f"chance is complete and the coefficient divides 0 by 0. Gwet's "
                f"AC1 and Brennan-Prediger are defined here (both give 1)."
            )
        raise ValueError(
            f"{prefix}: the coefficient is undefined on these ratings (it "
            f"came out as NaN), so there is no estimate to report."
        )

    # Resampling ------------------------------------------------------------- #

    @abstractmethod
    def _estimate_from_input(self, data: EstimatorInput) -> float:
        """
        Compute my coefficient from an EstimatorInput.

        It takes an EstimatorInput rather than a Ratings because its callers
        may pass resamples. K and the weights come with an EstimatorInput
        object, taken from ``self.estimator_input``.

        Parameters
        ----------
        data : EstimatorInput
            ``self.estimator_input``, a resample of it, or a leave-one-out
            subset of it.

        Returns
        -------
        float
            The coefficient, or NaN when it is undefined on this array.
        """
        # Just an extra precaution to ensure proper inheritance of the abstract method.
        raise NotImplementedError(
            f"{_ERROR_PREFIX}: _estimate_from_input() must be implemented "
            f"by subclass"
        )

    def _with_category_index(self, category_index: np.ndarray) -> EstimatorInput:
        """
        Use the same K and same weights from my EstimatorInput attribute, but
        with a new data array. Used by the permutation tests.
        """
        import dataclasses

        return dataclasses.replace(
            self.estimator_input, category_index=category_index
        )

    @cached_property
    def _bootstrap_draws(self) -> np.ndarray:
        """
        My bootstrap distribution, computed once and kept.

        The interval and the bootstrap Wald test read the same array.
        """
        return self._bootstrap_distribution()

    def _bootstrap_distribution(self) -> np.ndarray:
        """
        Return the bootstrap distribution as a numpy array of coefficients.
        One coefficient for each of the ``n_resamples`` resamples of the
        subjects, drawn with replacement.

        Returns
        -------
        np.ndarray
            Shape (n_resamples,). NaN entries mark resamples whose
            coefficient was undefined; they are not dropped so that they
            can be counted later.
        """
        from .resampling_functions import subject_bootstrap

        return np.array([
            self._estimate_from_input(resampled)
            for resampled in subject_bootstrap(
                self.estimator_input,
                n_resamples=self.config.n_resamples,
                random_state=self.config.random_state,
            )
        ], dtype=np.float64)

    def _jackknife_estimates(self) -> np.ndarray:
        """
        My coefficient with each subject left out in turn.

        BCa's acceleration is computed from these values. The "a" needs
        to know how much each subject moves the coefficient.

        Returns
        -------
        np.ndarray
            Shape (n_subjects,). NaN entries mark leave-one-out subsets whose
            coefficient was undefined.

        References
        ----------
        Efron, B., & Tibshirani, R. (1986). *Statistical Science*, 1(1), 54-77.
        Equation (8.5), p. 71.
        """
        from .resampling_functions import subject_jackknife

        return np.array([
            self._estimate_from_input(subset)
            for subset in subject_jackknife(self.estimator_input)
        ], dtype=np.float64)

    def _compute_ci(
        self,
        bootstrap_distribution: np.ndarray,
        point: float,
        jackknife_fn,
    ):
        """
        Build my interval from my draws: percentile or BCa.

        ``jackknife_fn`` is called only for BCa, whose acceleration needs the
        leave-one-out estimates; percentile never pays for them.
        ``parametric_null`` does not come here: it has no draws.
        """
        from .ci_methods import bca_ci, percentile_ci

        if self.config.ci_method == "percentile":
            return percentile_ci(bootstrap_distribution, self.config.alpha)
        if self.config.ci_method == "bca":
            return bca_ci(
                bootstrap_distribution,
                point,
                self.config.alpha,
                jackknife_estimates=jackknife_fn(),
            )
        raise ValueError(
            f"{_ERROR_PREFIX}: unknown ci_method '{self.config.ci_method}' "
            f"for a bootstrap interval. Expected 'percentile' or 'bca'."
        )

    @abstractmethod
    def _result(self, point: float, ci):
        """
        Package my point and interval (which holds its draws) into my result class.

        The last step of ``estimate()``, kept separate so that whatever
        computed the point and interval (``estimate()`` itself, or a
        permutation analysis that bootstrapped a pair or subset with its own
        seeds) gets the same result, built and checked the same way.
        """
        # Just an extra precaution to ensure proper inheritance of the abstract method.
        raise NotImplementedError(
            f"{_ERROR_PREFIX}: _result() must be implemented by subclass"
        )

    def _parametric_null_interval(self, point: float):
        """
        The interval from the null variance, for ``parametric_null``.

        Only coefficients with a published null variance override this
        (Cohen, Scott, Fleiss). Their configs and analyzers refuse
        ``parametric_null`` everywhere else; reaching here is a bug.
        """
        raise ValueError(
            f"{_ERROR_PREFIX}: {type(self).__name__} has no null variance, "
            f"so ci_method='parametric_null' cannot be used. This should have "
            f"been refused when the config was built; this is a bug."
        )

    # Private helpers -------------------------------------------------------- #

    _COEFFICIENT_KEY: str
    """
    How hypothesis test results name the coefficient (e.g. "fleiss_kappa").
    Set by each leaf.
    """

    def _agreement_profile(self):
        """
        My agreement profile, from my ratings. Every result carries one.
        """
        from ..intermediates.data_profiles import AgreementProfile

        return AgreementProfile.build_from_ratings(self.ratings)

    # Weights ---------------------------------------------------------------- #

    _ACCEPTS_WEIGHTS: bool = False
    """
    Whether this coefficient has a weighted form. Fleiss, Gwet's AC1 (as
    AC2), Brennan-Prediger, Krippendorff and Cohen say yes.
    """

    def _refuse_weights_if_unsupported(self) -> None:
        """
        Refuse ordered or weighted categories for a coefficient with no weighted form.

        Weights are declared in the semantics, so they arrive at the Analyzer
        object with the ratings. The analyzer must look at the ratings object,
        and if its coefficient cannot use weights, then it must throw a clear
        error instead of computing an unweighted number silently.
        """
        if self._ACCEPTS_WEIGHTS:
            return
        from ..semantics.categories import DistanceCategories

        categories = self.ratings.semantics.categories
        if isinstance(categories, DistanceCategories):
            # No prefix here: the leaf constructor that called this method
            # adds its own.
            raise ValueError(
                f"this coefficient has no weighted form, but the semantics "
                f"declares categories of kind {categories._KIND!r}. To "
                f"compute it, use a semantics with kind: unordered for these "
                f"ratings."
            )

    def _refuse_parametric_null_if_invalid(self, *, allow_weights: bool) -> None:
        """
        Refuse ``ci_method: parametric_null`` where its formula does not apply.

        The null variances behind it (Fleiss, Nee & Landis 1979 for Fleiss
        and Scott; Fleiss, Cohen & Everitt 1969 for Cohen) assume every
        subject has the same number of raters. The Fleiss one also has no
        weighted form, while Cohen's does, hence ``allow_weights``. The
        parametric null test checks the same rule in its tester.
        """
        if self.config.ci_method != "parametric_null":
            return
        from .variance_functions import parametric_null_problem

        problem = parametric_null_problem(
            self.balance_profile,
            weighted=getattr(self, "weights", None) is not None,
            allow_weights=allow_weights,
        )
        if problem is not None:
            raise ValueError(
                f"[{type(self).__name__}] Error: ci_method='parametric_null' "
                f"{problem}. Use ci_method='percentile' or 'bca'."
            )

    def _weights_kind(self) -> str:
        """How the result should name its weighting: identity, linear, quadratic or custom."""
        weights = getattr(self, "weights", None)
        return "identity" if weights is None else weights.kind

    def _weight_matrix(self) -> list[list[float]] | None:
        """The weight matrix for the result, as plain nested lists; None when unweighted."""
        weights = getattr(self, "weights", None)
        return None if weights is None else weights.matrix.tolist()
