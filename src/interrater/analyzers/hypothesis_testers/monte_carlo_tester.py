"""Base of the Monte Carlo tests."""

from __future__ import annotations

from .simulated_null_tester import SimulatedNullTester


class MonteCarloTester(SimulatedNullTester):
    """I am the abstract base of the tests that draw new answers."""
