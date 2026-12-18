"""Configuration for the parametric null test."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import ClassVar

from ...coefficient_support import PARAMETRIC_NULL_COEFFICIENTS
from .normal_theory_test_config import NormalTheoryTestConfig


@dataclass(frozen=True, kw_only=True)
class ParametricNullTestConfig(NormalTheoryTestConfig):
    """
    I configure the z-test with a published null variance.

    Fleiss' kappa and Scott's pi use Fleiss, Nee & Landis (1979); Cohen's
    kappa uses Fleiss, Cohen & Everitt (1969).
    """

    TESTER_METHOD: ClassVar[str] = "parametric_null"
    SUPPORTED_COEFFICIENTS: ClassVar[frozenset[str]] = (
        PARAMETRIC_NULL_COEFFICIENTS
    )
    _SUPPORT_REASON: ClassVar[str] = (
        "only these have a published null variance."
    )
    _NOT_APPLICABLE: ClassVar[dict[str, str]] = {
        "n_resamples": "This test draws nothing.",
        "random_state": "This test uses no random numbers.",
    }

    # Attribute declarations
    # Inherited from parent class NormalTheoryTestConfig
    coefficient_name: str
    alternative: str
    alpha: float
    # Hidden: here only to be refused with a reason (_NOT_APPLICABLE)
    n_resamples: None = field(default=None, repr=False, compare=False)
    random_state: None = field(default=None, repr=False, compare=False)
