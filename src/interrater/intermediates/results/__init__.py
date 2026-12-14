"""Everything an analysis produces: estimates, intervals, and test outcomes."""

from .panel_result import PanelResult
from .agreement_parts import AgreementParts
from .hypothesis_test_result import HypothesisTestResult

from .ci_results import (
    CIResult,
    BootstrapCIResult,
    PercentileBootstrapCIResult,
    BCABootstrapCIResult,
    EmptyBootstrapCIResult,
    ParametricCIResult,
)

from .analyzer_results import (
    PointEstimateResult,
    FleissKappaResult,
    ScottsPiResult,
    GwetsAC1Result,
    BrennanPredigerResult,
    KrippendorffAlphaResult,
    CohenKappaResult,
    CongerKappaResult,
    LightKappaResult,
)

from .permutation_results import (
    PermutationResult,
    PairwisePermutationResult,
    SubsetPermutationResult,
    MultiKSubsetResult,
)

__all__ = [
    "PanelResult",
    "AgreementParts",
    "CIResult",
    "BootstrapCIResult",
    "PercentileBootstrapCIResult",
    "BCABootstrapCIResult",
    "EmptyBootstrapCIResult",
    "ParametricCIResult",
    "PointEstimateResult",
    "FleissKappaResult",
    "ScottsPiResult",
    "GwetsAC1Result",
    "BrennanPredigerResult",
    "KrippendorffAlphaResult",
    "CohenKappaResult",
    "CongerKappaResult",
    "LightKappaResult",
    "PermutationResult",
    "PairwisePermutationResult",
    "SubsetPermutationResult",
    "MultiKSubsetResult",
    "HypothesisTestResult",
]
