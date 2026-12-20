"""Which coefficients each analysis method accepts.

The data contracts live in ``interrater.contracts``; this module holds the
method side: for each analysis that only some coefficients support, the
set of coefficient names it accepts. The configs check against these sets
when they are built.
"""

from __future__ import annotations

# ------------------------------------------------- Permutation Coefficients #

PAIRWISE_PERMUTATION_COEFFICIENTS: frozenset[str] = frozenset([
    "cohen_kappa",
    "scott_pi",
    "conger_kappa",
    "gwet_ac1",
    "fleiss_kappa",
    "brennan_prediger",
    "krippendorff_alpha",
])
"""Coefficients a pairwise permutation analysis accepts.

Every coefficient defined for two raters.
"""

SUBSET_PERMUTATION_COEFFICIENTS: frozenset[str] = frozenset([
    "fleiss_kappa",
    "gwet_ac1",
    "brennan_prediger",
    "krippendorff_alpha",
    # "percent_agreement",  # Future: needs an analyzer and config; the function exists
])
"""Coefficients a subset permutation analysis accepts.

Those defined for any number of raters. Scott's pi is left out; with more
than two raters it is Fleiss' kappa.
"""

# ------------------------------------------------------ Hypothesis tests #

ALL_COEFFICIENTS: frozenset[str] = frozenset([
    "fleiss_kappa",
    "scott_pi",
    "gwet_ac1",
    "brennan_prediger",
    "krippendorff_alpha",
    "cohen_kappa",
    "conger_kappa",
    "light_kappa",
])
"""Every agreement coefficient; each can be tested."""

PARAMETRIC_NULL_COEFFICIENTS: frozenset[str] = frozenset([
    "fleiss_kappa",
    "scott_pi",
    "cohen_kappa",
])
"""Coefficients with a published null variance.

Used by ``ci_method: parametric_null`` and ``tester_method:
parametric_null``.
"""

WEIGHTED_PARAMETRIC_NULL_COEFFICIENTS: frozenset[str] = frozenset([
    "cohen_kappa",
])
"""Coefficients whose published null variance has a weighted form.

Fleiss, Cohen & Everitt (1969) for Cohen's kappa.
"""
