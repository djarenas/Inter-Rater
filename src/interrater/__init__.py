"""
interrater
==========
Agreement between raters, for rating tasks where not every rater sees every
subject.
"""

from interrater.contracts import EMPTY
from interrater.semantics.categories import (
    DistanceCategories,
    OrderedCategories,
    UnorderedCategories,
    WeightedCategories,
)
from interrater.semantics.ratings_semantics import RatingsSemantics
from interrater.data_objects.ratings import Ratings
from interrater.cleaners.cleaner_config import CleanerConfig
from interrater.cleaners.frame_layout import FrameLayout
from interrater.cleaners.insufficient_data_policy import InsufficientDataPolicy
from interrater.cleaners.ratings_cleaner import RatingsCleaner

from interrater.intermediates.not_computed import NotComputed

from interrater.analyzers import FleissKappaAnalyzer, ScottPiAnalyzer, GwetAC1Analyzer, BrennanPredigerAnalyzer, KrippendorffAlphaAnalyzer, CohenKappaAnalyzer, CongerKappaAnalyzer, LightKappaAnalyzer
from interrater.analyzers.permutation_analysis import PairwisePermutationAnalysis, SubsetPermutationAnalysis
from interrater.analyzers.configs import FleissKappaConfig, ScottPiConfig, GwetAC1Config, BrennanPredigerConfig, KrippendorffAlphaConfig, CohenKappaConfig, CongerKappaConfig, LightKappaConfig, PairwisePermutationConfig, SubsetPermutationConfig, PermutationBootstrapMeanConfig, HypothesisTestConfig

from interrater.injectors import WithinSubjectInjector, RaterBootstrapInjector, PooledInjector, DistributionInjector, ExtremalInjector
from interrater.injectors.configs import WithinSubjectInjectorConfig, RaterBootstrapInjectorConfig, PooledInjectorConfig, DistributionInjectorConfig, ExtremalInjectorConfig

from importlib.metadata import version as _version, PackageNotFoundError

try:
    __version__ = _version("interrater")
except PackageNotFoundError:
    # No install metadata: a source tree on sys.path, as in analyses/.
    # Deliberately not a release number, so it cannot drift from
    # pyproject.toml.
    __version__ = "0.0.0+source"


# -- Lazy plotting exports -------------------------------------------------- #
#
# Plotting names import matplotlib, which is slow, so they resolve on first
# use (PEP 562); `import interrater` never imports matplotlib. They are left
# out of __all__ so that `from interrater import *` does not import it
# either; name one to import it.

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
    """Every public name, the lazy plotting ones included."""
    return sorted([*__all__, *_LAZY_EXPORTS])


__all__ = [
    "EMPTY",
    "UnorderedCategories",
    "OrderedCategories",
    "WeightedCategories",
    "DistanceCategories",
    "RatingsSemantics",
    "Ratings",
    "RatingsCleaner",
    "CleanerConfig",
    "FrameLayout",
    "InsufficientDataPolicy",
    # Analyzer objects
    "FleissKappaAnalyzer",
    "ScottPiAnalyzer",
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
    "ScottPiConfig",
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
    # Bootstrap of the mean over rater combinations: "correlated"
    # (resamples subjects once per draw) or "independent"
    "PermutationBootstrapMeanConfig",
    # Hypothesis tests: against coefficient = 0, or against independence
    # for Gwet's AC1 and Brennan-Prediger
    "HypothesisTestConfig",
    # Synthetic rater injectors, ordered by how much real structure they keep:
    # Echo, Clone, Chance, Chance, Extremal (conformist/dissenter/contrarian/median)
    "WithinSubjectInjector",
    "RaterBootstrapInjector",
    "PooledInjector",
    "DistributionInjector",
    "ExtremalInjector",
    # Configs for injectors
    "WithinSubjectInjectorConfig",
    "RaterBootstrapInjectorConfig",
    "PooledInjectorConfig",
    "DistributionInjectorConfig",
    "ExtremalInjectorConfig",
    # The plotting names are in _LAZY_EXPORTS, above
]
