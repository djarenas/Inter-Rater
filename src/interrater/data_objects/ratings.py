"""The data object: a validated array of ratings and what it means."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from .. import array_utils as _a
from ..contracts import EMPTY, INDEX_DTYPE, LABEL_DTYPE
from ..semantics.ratings_semantics import RatingsSemantics
from . import _ratings_validation as _v


class Ratings:
    """
    I am a validated array of ratings.

    I hold three things: a ``(n_subjects, n_raters)`` array of category
    positions, a label for each row, and the semantics that say what the
    positions mean. I do not clean, analyse, transform or count.

    My constructor raises rather than repairs. Anything holding me may
    assume my values are in range, my shape matches my semantics, every
    declared rater rated something, and every subject was rated at least
    twice.

    I hold the data as it is, not how it got here: what a cleaner dropped
    is in the cleaning report.

    I store nothing computed from my data, such as how skewed the
    categories are or whether the data is balanced; those are computed when
    asked (``check_my_balance``, ``to_nij_matrix``). This keeps me cheap to
    build, which matters because the permutation analysis builds one of me
    for every pair or subset.

    I allow empties. Raters need not have rated the same subjects, which is
    ordinary in, for example, systematic reviews, where each subject goes to
    a subset of raters. An empty says only that no rating exists there.
    'unsure' and 'abstain' are categories the rating task offered and a
    rater chose, and they count like any other answer.

    I cannot be changed once built. I copy what I am given, my arrays are
    read-only, and my attributes cannot be reassigned. To change the data,
    build a new Ratings.

    Attributes
    ----------
    category_index : np.ndarray
        (n_subjects, n_raters) int8, read-only. Each cell is a position in
        ``semantics.categories.names``, or EMPTY (-1). Column order is the
        declared rater order, never sorted.
    subject_ids : np.ndarray
        (n_subjects,) object, read-only. One label per row, in input order.
        Generated as ``subject0, subject1, ...`` when the data had none.
        May repeat only if the semantics allow it.
    semantics : RatingsSemantics
        Who the raters are, what the categories mean, and what the data was
        expected to look like.

    Examples
    --------
    >>> import numpy as np
    >>> from interrater.semantics import RatingsSemantics, UnorderedCategories
    >>> sem = RatingsSemantics(
    ...     raters=["ann", "bob"],
    ...     categories=UnorderedCategories(("include", "exclude")),
    ... )
    >>> r = Ratings(np.array([[0, 0], [1, 1], [0, 1]], dtype=np.int8), sem)
    >>> r.n_subjects, r.n_raters
    (3, 2)
    >>> r.subject_ids[0]
    'subject0'
    """

    # Attributes -------------------------------------------------------------  #

    category_index: np.ndarray
    # (n_subjects, n_raters) int8, C-contiguous, read-only after construction.
    # A cell is a position in semantics.categories.names, or EMPTY (-1).
    # K is owned by the semantics and is never inferred from these values:
    # category_index.max() + 1 is only ever a lower bound on K.

    subject_ids:    np.ndarray
    # (n_subjects,) object, holding real Python strings so long ids survive.
    # Row order is part of the data: the same rows in another order are not
    # equal.

    semantics:      RatingsSemantics
    # The declaration the contents were checked against.

    # Constructor ------------------------------------------------------------  #

    def __init__(
        self,
        category_index: np.ndarray,
        semantics:      RatingsSemantics,
        subject_ids:    Sequence[object] | None = None,
    ) -> None:
        category_index = np.asarray(category_index)
        self.semantics = semantics

        _v.validate_dtype(category_index)
        _v.validate_shape(category_index)
        # Values are checked before the cast to int8, which wraps: 256 would
        # become 0, a valid category, and a uint8 255 would become -1, EMPTY.
        _v.validate_values_in_categories(category_index, semantics)
        # A copy, so a later edit to the caller's array cannot reach it
        self.category_index = np.array(
            category_index, dtype=INDEX_DTYPE, order="C", copy=True
        )

        self.subject_ids = self._as_subject_ids(
            subject_ids, self.category_index.shape[0]
        )

        self._validate()
        self._freeze()

    @staticmethod
    def _as_subject_ids(
        subject_ids: Sequence[object] | None, n_rows: int
    ) -> np.ndarray:
        """Absent ids become positional ones; given ids are copied as given."""
        if subject_ids is None:
            return np.array(
                [f"subject{i}" for i in range(n_rows)], dtype=LABEL_DTYPE
            )
        return np.array(subject_ids, dtype=LABEL_DTYPE, copy=True)

    def _validate(self) -> None:
        """Every check on the data against the semantics, in order."""
        _v.validate_matches_raters(self.category_index, self.semantics)
        _v.validate_matches_n_subjects(self.category_index, self.semantics)
        _v.validate_values_in_categories(self.category_index, self.semantics)
        _v.validate_subject_ids_match_shape(self.category_index, self.subject_ids)
        _v.validate_subject_ids_unique(self.subject_ids, self.semantics)
        _v.validate_no_idle_raters(self.category_index, self.semantics)
        _v.validate_subjects_rated_twice(self.category_index, self.subject_ids)

    def _freeze(self) -> None:
        """
        Make the arrays read-only and block attribute changes, so nothing
        computed from this Ratings can go stale.
        """
        self.category_index = self.category_index.view()
        self.category_index.flags.writeable = False
        self.subject_ids = self.subject_ids.view()
        self.subject_ids.flags.writeable = False
        # Last: from here on, no attribute can be set or deleted
        object.__setattr__(self, "_frozen", True)

    def __setattr__(self, attr: str, value: object) -> None:
        """Allowed during construction only; afterwards, build a new Ratings."""
        if getattr(self, "_frozen", False):
            raise AttributeError(
                f"{_v._ERROR_PREFIX}: Ratings is read-only, so {attr} cannot be "
                f"set. Build a new Ratings to change the data."
            )
        object.__setattr__(self, attr, value)

    def __delattr__(self, attr: str) -> None:
        raise AttributeError(
            f"{_v._ERROR_PREFIX}: Ratings is read-only, so {attr} cannot be "
            f"deleted. Build a new Ratings to change the data."
        )

    # Public API -------------------------------------------------------------  #

    @property
    def n_subjects(self) -> int:
        """Rows: one per subject."""
        return int(self.category_index.shape[0])

    @property
    def n_raters(self) -> int:
        """Columns: one per declared rater."""
        return int(self.category_index.shape[1])

    @property
    def n_categories(self) -> int:
        """K, from the semantics. Never inferred from the values."""
        return self.semantics.n_categories

    def check_my_balance(self) -> bool:
        """
        Whether every subject was rated the same *number* of times.

        Not necessarily by the same raters: subject 1 may have gone to Ann
        and Bob and subject 2 to Cara and Dev. This is what exact Fleiss'
        kappa needs, and it is weaker than every rater rating every subject
        (``check_my_crossing``).

        Computed each time it is called, not stored.
        """
        return _a.is_balanced(self.category_index)

    def check_my_crossing(self) -> bool:
        """
        Whether every rater rated every subject, with no empties.

        Implies balance. Every pair of raters then shares all subjects, so
        pairwise coefficients are computed on the same subjects and can be
        compared directly.
        """
        return _a.is_crossed(self.category_index)

    def check_my_pairing(self) -> bool:
        """
        Whether there are exactly two raters and no empties: the shape
        Cohen's kappa uses.
        """
        return self.n_raters == 2 and self.check_my_crossing()

    def to_nij_matrix(self):
        """
        The counts matrix: for each subject, how many raters chose each
        category, ignoring empties. Rater identity is lost.

        Returns
        -------
        NijMatrix
            Shape (n_subjects, n_categories); entry (i, j) is how many
            raters chose category j for subject i.
        """
        from ..intermediates.estimator_parts.nij_matrix import NijMatrix

        return NijMatrix(
            matrix=_a.category_counts(self.category_index, self.n_categories)
        )

    # Comparison and display -------------------------------------------------  #

    def __eq__(self, other: object) -> bool:
        """
        Equal when both hold the same ratings, subject ids and semantics.

        Positional on both axes: rater order is the declared order, and the
        same rows in another order are not equal.
        """
        if not isinstance(other, Ratings):
            return NotImplemented
        return (
            self.semantics == other.semantics
            and self.category_index.shape == other.category_index.shape
            and np.array_equal(self.category_index, other.category_index)
            and np.array_equal(self.subject_ids, other.subject_ids)
        )

    __hash__ = None  # type: ignore[assignment]

    def __repr__(self) -> str:
        filled = int((self.category_index != EMPTY).sum())
        total  = self.n_subjects * self.n_raters
        return (
            f"Ratings(\n"
            f"    n_subjects = {self.n_subjects:,}\n"
            f"    raters     = {list(self.semantics.raters)}\n"
            f"    categories = {list(self.semantics.categories.names)}\n"
            f"    filled     = {filled:,} / {total:,} ({filled / total:.1%})\n"
            f")"
        )
