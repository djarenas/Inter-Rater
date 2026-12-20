"""
What `from interrater import ...` offers.

The top level holds what a user builds (semantics, cleaner, analyzers,
injectors and their configs), plus `Ratings`, `EMPTY` and `NotComputed`.
What an analysis hands back (results, intervals, tests, profiles, reports)
stays in its subpackage, such as `interrater.intermediates.results`.
"""

import importlib
import subprocess
import sys

import interrater
from interrater.intermediates.results.analyzer_results import COEFFICIENT_RESULTS


def test_every_exported_name_imports_once():
    assert len(interrater.__all__) == len(set(interrater.__all__))
    missing = [name for name in interrater.__all__ if not hasattr(interrater, name)]
    assert missing == []


# Each name that is not top-level, and the subpackage it imports from
_NOT_TOP_LEVEL = {
    "interrater.intermediates.results": [
        "PointEstimateResult", "FleissKappaResult", "ScottPiResult", "GwetAC1Result",
        "BrennanPredigerResult", "KrippendorffAlphaResult", "CohenKappaResult",
        "CongerKappaResult", "LightKappaResult", "PairwisePermutationResult",
        "SubsetPermutationResult", "MultiKSubsetResult", "CIResult", "BootstrapCIResult",
        "PercentileBootstrapCIResult", "BCABootstrapCIResult", "EmptyBootstrapCIResult",
        "ParametricCIResult", "HypothesisTestResult", "AgreementParts",
    ],
    "interrater.intermediates.data_profiles": [
        "BalanceProfile", "RaterProfile", "RaterSharedMatrix", "AgreementProfile",
        "PrevalenceBiasIndex",
    ],
    "interrater.reports": [
        "CleaningReport", "MatchingReport", "DropReport", "DropPass", "CategoryReport",
    ],
    "interrater.semantics": ["Categories", "build_categories"],
    "interrater.injectors": ["RaterInjector", "InjectorConfig"],
}


def test_what_an_analysis_returns_is_not_top_level():
    """Every result class, and the types found on a result, stay in their subpackage."""
    returned = {cls.__name__ for cls in COEFFICIENT_RESULTS.values()}
    listed = {name for names in _NOT_TOP_LEVEL.values() for name in names}
    assert returned <= listed
    for name in listed:
        assert name not in interrater.__all__
        assert not hasattr(interrater, name)


def test_not_top_level_names_import_from_their_subpackage():
    for module, names in _NOT_TOP_LEVEL.items():
        imported = importlib.import_module(module)
        for name in names:
            assert hasattr(imported, name), (module, name)


def test_not_computed_is_top_level():
    """Users check for it on results, so it stays at the top."""
    assert "NotComputed" in interrater.__all__


def test_import_does_not_load_matplotlib():
    """The plotting names resolve on first use, not at import."""
    code = "import sys, interrater; print('matplotlib' in sys.modules)"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "False"


def test_star_import_does_not_load_matplotlib():
    """The plotting names are left out of __all__, so * skips them."""
    code = "import sys; from interrater import *; print('matplotlib' in sys.modules)"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "False"


def test_plotting_names_still_import_by_name():
    """Out of __all__, but importable by name and listed by dir()."""
    for name in interrater._LAZY_EXPORTS:
        assert name not in interrater.__all__
        assert name in dir(interrater)
        assert callable(getattr(interrater, name))
