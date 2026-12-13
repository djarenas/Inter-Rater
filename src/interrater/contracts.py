"""
The array contract.

Every array function in the package takes one array:

    category_index : np.ndarray, (n_subjects, n_raters), int8, C-contiguous

Each cell is a position in ``Categories.names`` or ``EMPTY``. Subjects
are rows, so resampling subjects is ``category_index[idx]``. Integer
positions rather than strings make counts one ``bincount``, and -1 rather
than NaN keeps the array integer.

K always comes from ``Categories.n_categories``, never from the data. A
bootstrap draw can miss a rare category, and Gwet's AC1 and
Brennan-Prediger put K in their chance term, so K read off a draw would
move their values. The analyzer reads K from the semantics and passes it
down.
"""

from __future__ import annotations

import numpy as np

# ----------------------------------------------------------------- Sentinel #

EMPTY: int = -1
"""No rating in this cell.

Why it is empty (not shown, or left blank) is recorded by the cleaner, not
here. Every resampling function keeps empty cells empty. 'Unsure' or
'abstain' are categories, not empties.
"""

# ------------------------------------------------------------------- Dtypes #

INDEX_DTYPE: np.dtype = np.dtype(np.int8)
"""Storage type for the category index array.

Caps a rating task at 127 categories.
"""

LABEL_DTYPE: np.dtype = np.dtype(object)
"""Storage type for subject ids.

``object``, because a fixed-width string dtype would silently truncate long
ids.
"""

# ----------------------------------------------------------------- Minimums #

MIN_RATERS: int = 2
"""Fewer than two raters is not an agreement problem."""

MIN_SUBJECTS: int = 2
"""Fewer than two subjects leaves nothing to disagree about."""

MIN_RATINGS_PER_RATER: int = 2
"""Floor on how many subjects a rater must have rated.

A cleaner may set thresholds higher as a deliberate choice, but never lower.
"""

MIN_RATINGS_PER_SUBJECT: int = 2
"""Floor on how many raters must have rated a subject.

A subject rated once has nobody to disagree with: it joins no pairwise
comparison and contributes nothing to any group coefficient. A cleaner may set
its threshold higher as a deliberate choice, never lower.
"""

MIN_OVERLAP_HARD: int = 2
"""Fewest shared subjects for a pairwise coefficient.

Below two, kappa is undefined. Meeting it does not make the coefficient
precise.
"""

# ------------------------------------------------------------------- Guards #

GUARD_MAX_SUBSETS: int = 10_000
"""The most rater subsets a subset permutation analysis will enumerate.

Twenty raters give 184,756 subsets of size ten. Fixed: a config cannot raise
it.
"""

GUARD_MAX_EVALUATIONS: int = 2_000_000
"""Default for ``max_evaluations`` on the permutation configs.

A larger run is refused before it starts. At 50 to 260 microseconds per
evaluation, about 2 to 9 minutes.
"""

# ------------------------------------------------------------ Printing #

MAX_ROWS_PRINTED: int = 100
"""The most pairs or subsets a permutation result lists when printed.

Above it, ``print(result)`` keeps its header lines and points to
``result.to_frame()``, which always holds every row.
"""

# ------------------------------------------------- Permutation Coefficients #

PAIRWISE_PERMUTATION_COEFFICIENTS: frozenset[str] = frozenset([
    "cohen_kappa",
    "scotts_pi",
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
