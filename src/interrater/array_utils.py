"""
Counts over which cells hold a rating.

Each function takes the category_index array described in ``contracts``
and returns an array or a number. All of them except ``category_counts``
look only at whether a cell holds a rating. ``category_counts`` also reads
which category each cell holds, and returns the n_ij matrix.

They live here because more than one part of the package uses them: a
Ratings checks itself with them, the profiles report them, and the
estimators build their counts with them. Nothing here validates its input.
"""

from __future__ import annotations

import numpy as np

from .contracts import EMPTY

# Presence --------------------------------------------------------------------  #


def present_mask(category_index: np.ndarray) -> np.ndarray:
    """True where a rating exists."""
    return category_index != EMPTY


def n_per_subject(category_index: np.ndarray) -> np.ndarray:
    """How many raters rated each subject."""
    # axis=1: one count per subject
    return present_mask(category_index).sum(axis=1).astype(np.int32)


def n_per_rater(category_index: np.ndarray) -> np.ndarray:
    """How many subjects each rater rated."""
    return present_mask(category_index).sum(axis=0).astype(np.int32)


def category_counts(
    category_index: np.ndarray, n_categories: int
) -> np.ndarray:
    """
    The n_ij matrix: how many raters put subject i in category j.

    Rows are subjects, columns are categories. Empty cells contribute
    nothing, so a row sums to the number of raters who rated that subject,
    not to the number of raters in the rating task.
    """
    n_subjects = category_index.shape[0]
    present    = present_mask(category_index)
    row_index  = np.repeat(np.arange(n_subjects), present.sum(axis=1))
    flat       = (
        row_index * n_categories + category_index[present].astype(np.int64)
    )
    counts     = np.bincount(flat, minlength=n_subjects * n_categories)
    return counts.reshape(n_subjects, n_categories).astype(np.int32)


# Shared subjects -------------------------------------------------------------  #


def pairwise_overlap(category_index: np.ndarray) -> np.ndarray:
    """
    Shared-subject counts, (n_raters, n_raters).

    Cell (a, b) is how many subjects both a and b rated; the diagonal is each
    rater's total.
    """
    present = present_mask(category_index).astype(np.int32)
    return present.T @ present


# Structure -------------------------------------------------------------------  #


def is_balanced(category_index: np.ndarray) -> bool:
    """
    Whether every subject was rated by the same number of raters.

    Not necessarily the same raters. Exact Fleiss' kappa requires this.
    """
    return len(np.unique(n_per_subject(category_index))) == 1


def is_crossed(category_index: np.ndarray) -> bool:
    """Whether every rater rated every subject."""
    return bool(present_mask(category_index).all())


def raters_per_subject(category_index: np.ndarray) -> int | None:
    """The number of raters every subject has, or None when it varies."""
    counts = np.unique(n_per_subject(category_index))
    return int(counts[0]) if len(counts) == 1 else None


def subject_count_distribution(category_index: np.ndarray) -> dict[int, int]:
    """How many subjects were rated how many times: ``{2: 1614, 3: 3}``."""
    values, howmany = np.unique(n_per_subject(category_index), return_counts=True)
    return {int(v): int(n) for v, n in zip(values, howmany)}

