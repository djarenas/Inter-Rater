"""Configuration for the tests that take p from a normal z."""

from __future__ import annotations

from dataclasses import dataclass

from .hypothesis_test_config import HypothesisTestConfig


@dataclass(frozen=True, kw_only=True)
class NormalTheoryTestConfig(HypothesisTestConfig):
    """I am the abstract base of the configs for z-tests."""

    # Attribute declarations
    # Inherited from parent class HypothesisTestConfig
    coefficient_name: str
    alternative: str
    alpha: float
