"""Result base for individual marginal coefficients."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from .point_estimate_result import PointEstimateResult

if TYPE_CHECKING:
    from ...data_profiles.balance_profile import BalanceProfile
    from ...data_profiles.rater_profile import RaterProfile
    from ...data_profiles.agreement_profile import AgreementProfile
    from ...not_computed import NotComputed
    from ..agreement_parts import AgreementParts
    from ..ci_results.ci_result import CIResult

_ERROR_PREFIX = "[IndividualMarginalResult] Error"
_TOL = 1e-9


@dataclass(frozen=True, kw_only=True)
class IndividualMarginalResult(PointEstimateResult):
    """
    I am the base for results of individual marginal coefficients:
    coefficients that use each rater's own category distribution rather than
    pooling marginals across all raters.

    Individual marginal coefficients (Cohen, Conger, Light) require rater
    identity: you must know which rater gave which rating to compute
    per-rater marginals. My child classes build their chance terms from the
    marginals in my agreement profile, one row per rater, and check their
    parts against them. PointEstimateResult checks that those rows are my
    rater profile's raters, in order.

    I mirror IndividualMarginalAnalyzer, which produces my child classes'
    objects, and give them _marginal_rows. Downstream code can also check
    isinstance(result, IndividualMarginalResult) to know the coefficient
    came from rater-identity-aware analysis.

    Attributes
    ----------
    (All inherited from PointEstimateResult and PanelResult; I add none.)
    """

    # Attribute declarations

    # Inherited from parent class PanelResult
    balance_profile: BalanceProfile
    rater_profile: RaterProfile
    ci_method: str
    weights_type: str
    weight_matrix: list[list[float]] | None
    random_state: int | None

    # Inherited from parent class PointEstimateResult
    point_estimate: float
    confidence_interval: CIResult
    parts: AgreementParts | NotComputed
    kappa_max: float | NotComputed
    agreement_profile: AgreementProfile

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate my attributes; all my checks are my parents'."""
        try:
            super().__post_init__()
        except (ValueError, TypeError) as exc:
            raise type(exc)(f"{_ERROR_PREFIX}: {exc}") from exc

    # Static methods ------------------------------------------------------- #

    @staticmethod
    def _same(a: float, b: float) -> bool:
        """Equal within tolerance, NaN equal only to NaN."""
        if math.isnan(a) or math.isnan(b):
            return math.isnan(a) and math.isnan(b)
        return abs(a - b) <= _TOL

    @staticmethod
    def _unweighted_pair_kappa_max(p_a: np.ndarray, p_b: np.ndarray) -> float:
        """
        Cohen's (1960) ceiling for one pair, from their marginals: Po can be at
        most Sum_j min(p_aj, p_bj), and Pe is Sum_j p_aj p_bj.
        """
        pe = float((p_a * p_b).sum())
        if np.isclose(pe, 1.0):
            return float("nan")
        return (float(np.minimum(p_a, p_b).sum()) - pe) / (1.0 - pe)

    def _marginal_rows(self) -> np.ndarray:
        """Each rater's marginals from my profile, shape (n_raters, K)."""
        return np.array([
            list(row.values())
            for row in self.agreement_profile.rater_marginals.values()
        ], dtype=float)
