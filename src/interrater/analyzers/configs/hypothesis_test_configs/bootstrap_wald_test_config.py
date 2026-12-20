"""Configuration for the bootstrap Wald test."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import ClassVar

from ...coefficient_support import ALL_COEFFICIENTS
from .wald_test_config import WaldTestConfig


@dataclass(frozen=True, kw_only=True)
class BootstrapWaldTestConfig(WaldTestConfig):
    """
    I configure the z-test whose SE is the SD of the analyzer's bootstrap.

    The draws are the analyzer's, set in the analyzer config.
    """

    TESTER_METHOD: ClassVar[str] = "bootstrap_wald"
    SUPPORTED_COEFFICIENTS: ClassVar[frozenset[str]] = ALL_COEFFICIENTS
    _NOT_APPLICABLE: ClassVar[dict[str, str]] = {
        "n_resamples": (
            "The SE comes from the analyzer's bootstrap; set n_resamples in "
            "the analyzer config."
        ),
        "random_state": (
            "The SE comes from the analyzer's bootstrap; set random_state in "
            "the analyzer config."
        ),
    }

    # Attribute declarations
    # Inherited from parent class WaldTestConfig
    coefficient_name: str
    alternative: str
    alpha: float
    # Hidden: here only to be refused with a reason (_NOT_APPLICABLE)
    n_resamples: None = field(default=None, repr=False, compare=False)
    random_state: None = field(default=None, repr=False, compare=False)
