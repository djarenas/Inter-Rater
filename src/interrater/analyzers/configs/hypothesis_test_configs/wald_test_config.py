"""Configuration for the Wald tests."""

from __future__ import annotations

from dataclasses import dataclass

from .normal_theory_test_config import NormalTheoryTestConfig


@dataclass(frozen=True, kw_only=True)
class WaldTestConfig(NormalTheoryTestConfig):
    """I am the abstract base of the configs with the SE at the estimate."""

    # Attribute declarations
    # Inherited from parent class NormalTheoryTestConfig
    coefficient_name: str
    alternative: str
    alpha: float
