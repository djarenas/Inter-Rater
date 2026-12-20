"""Base of the Wald tests."""

from __future__ import annotations

from .normal_theory_tester import NormalTheoryTester


class WaldTester(NormalTheoryTester):
    """I am the abstract base of the z-tests with the SE at the estimate."""
