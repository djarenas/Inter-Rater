"""Base of the permutation tests."""

from __future__ import annotations

from .simulated_null_tester import SimulatedNullTester


class PermutationTester(SimulatedNullTester):
    """I am the abstract base of the tests that shuffle the answers."""
