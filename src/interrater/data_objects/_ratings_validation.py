"""
Validation for Ratings.

Everything here raises. The semantics declare what the data should look
like but never see an array; these checks compare the two when a Ratings
is built.
"""

from __future__ import annotations

import numpy as np

from ..contracts import EMPTY, MIN_RATINGS_PER_SUBJECT, MIN_SUBJECTS
from ..semantics.ratings_semantics import RatingsSemantics

_ERROR_PREFIX = "[Ratings] Error"


# The array on its own --------------------------------------------------------  #


def validate_dtype(category_index: np.ndarray) -> None:
    if category_index.dtype.kind == "f":
        raise TypeError(
            f"{_ERROR_PREFIX}: category_index must be an integer array, got dtype "
            f"{category_index.dtype}. Floats usually mean NaN was used for "
            f"absent ratings; use EMPTY ({EMPTY}) instead, which keeps the "
            f"array integral and indexable."
        )
    if category_index.dtype.kind not in "iu":
        raise TypeError(
            f"{_ERROR_PREFIX}: category_index must be an integer array, got dtype "
            f"{category_index.dtype}. Category names are resolved to positions "
            f"by the cleaner, so the array should hold integers."
        )


def validate_shape(category_index: np.ndarray) -> None:
    if category_index.ndim != 2:
        raise ValueError(
            f"{_ERROR_PREFIX}: category_index must be 2-dimensional "
            f"(n_subjects, n_raters), got shape {category_index.shape}."
        )
    if category_index.shape[0] < MIN_SUBJECTS:
        raise ValueError(
            f"{_ERROR_PREFIX}: needs at least {MIN_SUBJECTS} subjects, got "
            f"{category_index.shape[0]}."
        )


# The array against the declaration -------------------------------------------  #


def validate_matches_raters(
    category_index: np.ndarray, semantics: RatingsSemantics
) -> None:
    found = category_index.shape[1]
    if found != semantics.n_raters:
        raise ValueError(
            f"{_ERROR_PREFIX}: was given {found} rater column(s) but its semantics declare "
            f"{semantics.n_raters}: {list(semantics.raters)}. Check the file "
            f"for an extra column; if it is a real rater, add them to the "
            f"semantics."
        )


def validate_matches_n_subjects(
    category_index: np.ndarray, semantics: RatingsSemantics
) -> None:
    if semantics.n_subjects is None:
        return
    found = category_index.shape[0]
    if found != semantics.n_subjects:
        raise ValueError(
            f"{_ERROR_PREFIX}: was given {found:,} subject row(s) but its semantics expect "
            f"{semantics.n_subjects:,}. Either the file is not the one the "
            f"rating task describes, or a cleaner dropped rows it should not "
            f"have. "
            f"Set n_subjects to None in the semantics for no expectation."
        )


def validate_values_in_categories(
    category_index: np.ndarray, semantics: RatingsSemantics
) -> None:
    n_categories = semantics.n_categories
    illegal      = (category_index < EMPTY) | (category_index >= n_categories)
    n_bad        = int(illegal.sum())
    if n_bad:
        examples = np.unique(category_index[illegal])[:3].tolist()
        raise ValueError(
            f"{_ERROR_PREFIX}: category_index holds {n_bad:,} value(s) outside its "
            f"categories (e.g. {examples}). Valid values are "
            f"0..{n_categories - 1}, "
            f"indexing {list(semantics.categories.names)}, or EMPTY ({EMPTY}). "
            f"Use a cleaner to map raw responses onto the categories first."
        )


# Subject ids -----------------------------------------------------------------  #


def validate_subject_ids_match_shape(
    category_index: np.ndarray, subject_ids: np.ndarray
) -> None:
    if len(subject_ids) != category_index.shape[0]:
        raise ValueError(
            f"{_ERROR_PREFIX}: has {category_index.shape[0]:,} subject row(s) but "
            f"{len(subject_ids):,} subject id(s). Every row needs a label."
        )


def validate_subject_ids_unique(
    subject_ids: np.ndarray, semantics: RatingsSemantics
) -> None:
    if not semantics.unique_subjects:
        return
    uniques, counts = np.unique(subject_ids, return_counts=True)
    repeated = uniques[counts > 1]
    if repeated.size:
        raise ValueError(
            f"{_ERROR_PREFIX}: has {repeated.size:,} subject id(s) appearing more than "
            f"once (e.g. {repeated[:3].tolist()}). That is usually an export "
            f"that duplicated rows. If the rating task deliberately re-shows "
            f"subjects, set unique_subjects=False in the semantics."
        )


# Nothing may be entirely absent ----------------------------------------------  #


def validate_no_idle_raters(
    category_index: np.ndarray, semantics: RatingsSemantics
) -> None:
    rated = (category_index != EMPTY).sum(axis=0)
    idle  = np.flatnonzero(rated == 0)
    if idle.size:
        names = [semantics.raters[i] for i in idle[:3]]
        raise ValueError(
            f"{_ERROR_PREFIX}: has {idle.size} declared rater(s) who rated nothing at all "
            f"(e.g. {names}). A rater with no ratings contributes to no "
            f"coefficient and makes per-rater rates undefined. Drop them from "
            f"the semantics, or find out why their column is empty."
        )


def validate_subjects_rated_twice(
    category_index: np.ndarray, subject_ids: np.ndarray
) -> None:
    rated = (category_index != EMPTY).sum(axis=1)
    short = np.flatnonzero(rated < MIN_RATINGS_PER_SUBJECT)
    if short.size:
        unrated = int((rated[short] == 0).sum())
        once    = short.size - unrated
        found   = []
        if unrated:
            found.append(f"{unrated:,} rated by nobody")
        if once:
            found.append(f"{once:,} rated by only one rater")
        raise ValueError(
            f"{_ERROR_PREFIX}: needs at least {MIN_RATINGS_PER_SUBJECT} "
            f"ratings per subject; has {' and '.join(found)} (e.g. "
            f"{subject_ids[short][:3].tolist()}). A subject with fewer than two "
            f"ratings joins no comparison; drop these in the cleaner."
        )
