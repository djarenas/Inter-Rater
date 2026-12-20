"""Configuration for the tests that draw a null distribution."""

from __future__ import annotations

from dataclasses import dataclass
from typing import ClassVar

from ...coefficient_support import ALL_COEFFICIENTS
from .hypothesis_test_config import HypothesisTestConfig


@dataclass(frozen=True, kw_only=True)
class SimulatedNullTestConfig(HypothesisTestConfig):
    """
    I am the abstract base of the configs for tests that draw their null.

    Attributes
    ----------
    n_resamples : int, default 5000
        Number of draws, at least 1.
    random_state : int, default 42
        Seed of the draws, 0 or more.
    """

    SUPPORTED_COEFFICIENTS: ClassVar[frozenset[str]] = ALL_COEFFICIENTS

    # Attribute declarations
    # Inherited from parent class HypothesisTestConfig
    coefficient_name: str
    alternative: str
    alpha: float
    # Populated at this level
    n_resamples: int = 5000
    random_state: int = 42

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate the shared fields, then the draw count and seed."""
        super().__post_init__()
        for name, low in (("n_resamples", 1), ("random_state", 0)):
            value = getattr(self, name)
            # bool is a subclass of int, so True would pass as 1
            if isinstance(value, bool) or not isinstance(value, int):
                raise TypeError(
                    f"{self._error_prefix}: {name} must be an integer, "
                    f"got {type(value).__name__}."
                )
            if value < low:
                raise ValueError(
                    f"{self._error_prefix}: {name} must be {low} or more, "
                    f"got {value}."
                )
