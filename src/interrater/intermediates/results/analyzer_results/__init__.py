"""
Single-coefficient results: one point estimate, one interval, one dataset.
"""

from .point_estimate_result import PointEstimateResult
from .fleiss_kappa_result import FleissKappaResult
from .scotts_pi_result import ScottsPiResult
from .gwets_ac1_result import GwetsAC1Result
from .brennan_prediger_result import BrennanPredigerResult
from .krippendorff_alpha_result import KrippendorffAlphaResult
from .cohen_kappa_result import CohenKappaResult
from .conger_kappa_result import CongerKappaResult
from .light_kappa_result import LightKappaResult

# Config name -> the coefficient's result class, built from each class's own
# COEFFICIENT_NAME. The one place a name like "fleiss_kappa" is looked up, for
# the result class and for what the coefficient is called (PRINTED_NAME,
# SYMBOL).
COEFFICIENT_RESULTS: dict[str, type[PointEstimateResult]] = {
    cls.COEFFICIENT_NAME: cls
    for cls in (
        FleissKappaResult,
        ScottsPiResult,
        GwetsAC1Result,
        BrennanPredigerResult,
        KrippendorffAlphaResult,
        CohenKappaResult,
        CongerKappaResult,
        LightKappaResult,
    )
}


def result_class_for(coefficient: str) -> type[PointEstimateResult]:
    """The result class from a config name."""
    try:
        return COEFFICIENT_RESULTS[coefficient]
    except KeyError:
        raise ValueError(
            f"[analyzer_results] Error: unknown coefficient {coefficient!r}. "
            f"Known: {sorted(COEFFICIENT_RESULTS)}."
        ) from None


__all__ = [
    "COEFFICIENT_RESULTS",
    "result_class_for",
    "PointEstimateResult",
    "FleissKappaResult",
    "ScottsPiResult",
    "GwetsAC1Result",
    "BrennanPredigerResult",
    "KrippendorffAlphaResult",
    "CohenKappaResult",
    "CongerKappaResult",
    "LightKappaResult",
]
