"""
interrater
==========
Agreement between raters, for rating tasks where not every rater sees every
subject.
"""

from interrater.contracts import EMPTY
from interrater.semantics.categories import (
    Categories,
    DistanceCategories,
    OrderedCategories,
    UnorderedCategories,
    WeightedCategories,
    build_categories,
)
from interrater.semantics.ratings_semantics import RatingsSemantics
from interrater.data_objects.ratings import Ratings
from interrater.data_objects.balanced_ratings import BalancedRatings
from interrater.cleaners.cleaner_config import CleanerConfig
from interrater.cleaners.frame_layout import FrameLayout
from interrater.cleaners.insufficient_data_policy import InsufficientDataPolicy
from interrater.cleaners.ratings_cleaner import RatingsCleaner

from interrater.intermediates.not_computed import NotComputed
from interrater.intermediates.data_profiles import (
    AgreementProfile,
    BalanceProfile,
    PrevalenceBiasIndex,
    RaterProfile,
    RaterSharedMatrix,
)
from interrater.intermediates.results import AgreementParts
from interrater.intermediates.results.hypothesis_test_result import HypothesisTestResult
from interrater.intermediates.results.ci_results import (
    BCABootstrapCIResult,
    BootstrapCIResult,
    CIResult,
    EmptyBootstrapCIResult,
    ParametricCIResult,
    PercentileBootstrapCIResult,
)
from interrater.intermediates.results.analyzer_results import (
    BrennanPredigerResult,
    CohenKappaResult,
    CongerKappaResult,
    FleissKappaResult,
    GwetsAC1Result,
    KrippendorffAlphaResult,
    LightKappaResult,
    PointEstimateResult,
    ScottsPiResult,
)
from interrater.intermediates.results.permutation_results.pairwise_permutation_result import (
    PairwisePermutationResult,
)
from interrater.intermediates.results.permutation_results.subset_permutation_result import (
    SubsetPermutationResult,
)
from interrater.intermediates.results.permutation_results.multi_k_subset_result import (
    MultiKSubsetResult,
)

from interrater.analyzers import FleissKappaAnalyzer, ScottsAnalyzer, GwetAC1Analyzer, BrennanPredigerAnalyzer, KrippendorffAlphaAnalyzer, CohenKappaAnalyzer, CongerKappaAnalyzer, LightKappaAnalyzer
from interrater.analyzers.permutation_analysis import PairwisePermutationAnalysis, SubsetPermutationAnalysis
from interrater.analyzers.configs import FleissKappaConfig, ScottsConfig, GwetAC1Config, BrennanPredigerConfig, KrippendorffAlphaConfig, CohenKappaConfig, CongerKappaConfig, LightKappaConfig, PairwisePermutationConfig, SubsetPermutationConfig, PermutationBootstrapMeanConfig, HypothesisTestConfig

from interrater.injectors import RaterInjector, WithinSubjectInjector, RaterBootstrapInjector, PooledInjector, DistributionInjector, ExtremalInjector
from interrater.injectors.configs import InjectorConfig, WithinSubjectInjectorConfig, RaterBootstrapInjectorConfig, PooledInjectorConfig, DistributionInjectorConfig, ExtremalInjectorConfig

from interrater.reports.cleaning_report import CleaningReport
from interrater.reports.matching_report import MatchingReport
from interrater.reports.drop_report import DropPass, DropReport
from interrater.reports.category_report import CategoryReport

from importlib.metadata import version as _version, PackageNotFoundError

try:
    __version__ = _version("interrater")
except PackageNotFoundError:
    # Reached only when there is no install metadata at all -- a source tree
    # placed on sys.path, which is how the scripts in analyses/ run. An
    # editable install does register metadata and takes the branch above.
    #
    # Deliberately not a release number. A hard-coded one here drifts from
    # pyproject.toml and then reports a release that did not produce the
    # numbers, which has cost this project real time. pyproject.toml is the
    # single place the release is declared; this string says only that the
    # declaration was not available.
    __version__ = "0.0.0+source"


# -- Lazy plotting exports -------------------------------------------------- #
#
# The plotting functions import matplotlib, which costs roughly 2.5 seconds.
# Nobody computing a coefficient should pay that, so these names are
# resolved on first use rather than at import time (PEP 562). The effect is
# that `from interrater import plot_pairwise_permutation` works exactly as if
# it were imported above, while `import interrater` never touches matplotlib.
#
# This also keeps matplotlib separable: if it ever moves to an optional
# extra, `import interrater` keeps working and only these names raise.

_LAZY_EXPORTS = {
    "plot_pairwise_permutation": "interrater.visualizers",
    "plot_subset_sorted": "interrater.visualizers",
    "plot_subset_strip": "interrater.visualizers",
    "plot_bootstrap_distribution": "interrater.visualizers",
    "plot_null_distribution": "interrater.visualizers",
    "RaterProfilePlotter": "interrater.visualizers",
    "BalanceProfilePlotter": "interrater.visualizers",
    "AgreementProfilePlotter": "interrater.visualizers",
}


def __getattr__(name: str):
    """Resolve a lazily exported name on first access, then cache it."""
    module_path = _LAZY_EXPORTS.get(name)
    if module_path is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

    from importlib import import_module

    value = getattr(import_module(module_path), name)
    globals()[name] = value  # subsequent lookups skip __getattr__ entirely
    return value


def __dir__() -> list[str]:
    return sorted(__all__)


__all__ = [
    "EMPTY",
    "Categories",
    "UnorderedCategories",
    "OrderedCategories",
    "WeightedCategories",
    "DistanceCategories",
    "build_categories",
    "RatingsSemantics",
    "Ratings",
    "BalancedRatings",
    "RatingsCleaner",
    "CleanerConfig",
    "FrameLayout",
    "InsufficientDataPolicy",
    "CleaningReport",
    "MatchingReport",
    "DropReport",
    "DropPass",
    "CategoryReport",
    # Analyzer objects
    "FleissKappaAnalyzer",
    "ScottsAnalyzer",
    "GwetAC1Analyzer",
    "BrennanPredigerAnalyzer",
    "KrippendorffAlphaAnalyzer",
    "CohenKappaAnalyzer",
    "CongerKappaAnalyzer",
    "LightKappaAnalyzer",
    # Permutation analyses
    "PairwisePermutationAnalysis",
    "SubsetPermutationAnalysis",
    # Configs for Analyzers
    "FleissKappaConfig",
    "ScottsConfig",
    "GwetAC1Config",
    "BrennanPredigerConfig",
    "KrippendorffAlphaConfig",
    "CohenKappaConfig",
    "CongerKappaConfig",
    "LightKappaConfig",
    "PairwisePermutationConfig",
    "SubsetPermutationConfig",
    # Stands in for a value that does not apply, with the reason
    "NotComputed",
    # What an analysis hands back: results, their intervals and tests, and
    # the profiles of the data they carry. Exported so they can be named in
    # an isinstance check or a type hint.
    "PointEstimateResult",
    "FleissKappaResult",
    "ScottsPiResult",
    "GwetsAC1Result",
    "BrennanPredigerResult",
    "KrippendorffAlphaResult",
    "CohenKappaResult",
    "CongerKappaResult",
    "LightKappaResult",
    "PairwisePermutationResult",
    "SubsetPermutationResult",
    "MultiKSubsetResult",
    "CIResult",
    "BootstrapCIResult",
    "PercentileBootstrapCIResult",
    "BCABootstrapCIResult",
    "EmptyBootstrapCIResult",
    "ParametricCIResult",
    "HypothesisTestResult",
    "AgreementParts",
    "BalanceProfile",
    "RaterProfile",
    "RaterSharedMatrix",
    "AgreementProfile",
    "PrevalenceBiasIndex",
    # Bootstrap of the mean over rater combinations: "correlated"
    # (resamples subjects once per draw) or "independent"
    "PermutationBootstrapMeanConfig",
    # Hypothesis testing against H0: coefficient = 0
    "HypothesisTestConfig",
    # Synthetic rater injectors, ordered by how much real structure they keep:
    # Echo, Clone, Chance, Chance, Extremal (conformist/dissenter/contrarian/median)
    "WithinSubjectInjector",
    "RaterBootstrapInjector",
    "PooledInjector",
    "DistributionInjector",
    "ExtremalInjector",
    "RaterInjector",
    # Configs for injectors
    "WithinSubjectInjectorConfig",
    "RaterBootstrapInjectorConfig",
    "PooledInjectorConfig",
    "DistributionInjectorConfig",
    "ExtremalInjectorConfig",
    "InjectorConfig",
    # Plotting (imported lazily; see above)
    "plot_pairwise_permutation",
    "plot_subset_sorted",
    "plot_subset_strip",
    "plot_bootstrap_distribution",
    "plot_null_distribution",
    "RaterProfilePlotter",
    "BalanceProfilePlotter",
    "AgreementProfilePlotter",
]
