"""Profile describing the balance structure of ratings."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from ...array_utils import n_per_subject as get_n_per_subject

if TYPE_CHECKING:
    from ...data_objects.ratings import Ratings

_ERROR_PREFIX = "[BalanceProfile] Error"


@dataclass(frozen=True, eq=False, kw_only=True)
class BalanceProfile:
    """
    I describe whether ratings are balanced and how they are distributed.

    In the ratings context, balance means: Are all subjects rated the same
    number of times? If not, what's the distribution? I exist because
    visualization and interpretation may depend on understanding the data
    shape, and not just the coefficient value. Notice that data can be
    incomplete (i.e. not every subject was rated by all raters, but still it
    can be balanced).

    If is_balanced is True, raters_per_subject says how many raters every
    subject had. If False, it is None, and subject_counts holds the
    distribution for diagnostics and visualization. subject_counts is there
    in either case: {2: 199} for 199 subjects rated twice.

    Attributes
    ----------
    n_per_subject : ndarray
        How many raters rated each subject. My only field: the properties
        below are worked out from it, so none of them can disagree with it.

    Properties
    ----------
    is_balanced : bool
        Every subject was rated the same number of times.
    subject_counts : dict[int, int]
        Distribution: {n_raters: count}. Example: {2: 1614, 3: 3} means 1614
        subjects had 2 raters, 3 subjects had 3 raters.
    raters_per_subject : int | None
        If is_balanced, the constant number of raters per subject. None if
        unbalanced.
    n_subjects : int
        How many subjects there are.
    max_raters_per_subject : int
        The most raters any subject had.
    """

    # Attribute declarations
    # The only field; the rest are properties, below
    n_per_subject: np.ndarray

    # Constructor ------------------------------------------------------------ #

    def __post_init__(self) -> None:
        """Validate n_per_subject, then keep my own int64 copy of it."""
        values = self.n_per_subject
        if not isinstance(values, np.ndarray):
            raise TypeError(
                f"{_ERROR_PREFIX}: n_per_subject must be numpy array, "
                f"got {type(values).__name__}"
            )
        if values.ndim != 1:
            raise ValueError(
                f"{_ERROR_PREFIX}: n_per_subject must be 1-dimensional, one "
                f"entry per subject, got shape {values.shape}"
            )
        if values.dtype.kind not in "iu":
            raise TypeError(
                f"{_ERROR_PREFIX}: n_per_subject must hold integers (counts "
                f"of raters), got dtype {values.dtype}"
            )
        if values.size == 0:
            raise ValueError(f"{_ERROR_PREFIX}: n_per_subject is empty")
        if np.any(values <= 0):
            raise ValueError(
                f"{_ERROR_PREFIX}: all values in n_per_subject must be > 0, "
                f"got min {values.min()}"
            )
        # My own copy: a later edit to the caller's array must not reach me
        object.__setattr__(
            self, "n_per_subject", np.array(values, dtype=np.int64, copy=True)
        )

    # Properties ------------------------------------------------------------- #

    @property
    def is_balanced(self) -> bool:
        """Whether every subject was rated the same number of times."""
        return bool(np.all(self.n_per_subject == self.n_per_subject[0]))

    @property
    def subject_counts(self) -> dict[int, int]:
        """How many subjects had each number of raters: {2: 1614, 3: 3}."""
        values, howmany = np.unique(self.n_per_subject, return_counts=True)
        return {int(v): int(n) for v, n in zip(values, howmany)}

    @property
    def raters_per_subject(self) -> int | None:
        """The constant number of raters per subject, or None if unbalanced."""
        return int(self.n_per_subject[0]) if self.is_balanced else None

    @property
    def n_subjects(self) -> int:
        """Return the number of subjects."""
        return len(self.n_per_subject)

    @property
    def max_raters_per_subject(self) -> int:
        """The most raters any subject had."""
        return int(self.n_per_subject.max())

    # Public API ------------------------------------------------------------- #

    @classmethod
    def build_from_ratings(cls, ratings: Ratings) -> BalanceProfile:
        """
        Construct a BalanceProfile from a Ratings object.

        Parameters
        ----------
        ratings : Ratings
            The ratings to analyze.

        Returns
        -------
        BalanceProfile
            A profile describing the balance structure.
        """
        return cls(n_per_subject=get_n_per_subject(ratings.category_index))

    def summary(self) -> dict:
        """
        Return a plain-type summary of the balance structure.

        Returns
        -------
        dict
            Keys always include 'is_balanced', 'n_subjects',
            'max_raters_per_subject'. If balanced, adds 'raters_per_subject'.
            If unbalanced, adds 'subject_counts'.
        """
        result: dict = {
            "is_balanced": self.is_balanced,
            "n_subjects": self.n_subjects,
            "max_raters_per_subject": self.max_raters_per_subject,
        }

        if self.is_balanced:
            result["raters_per_subject"] = self.raters_per_subject
        else:
            result["subject_counts"] = dict(self.subject_counts)

        return result

    # Comparison and display ------------------------------------------------ #

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, BalanceProfile):
            return NotImplemented
        return np.array_equal(self.n_per_subject, other.n_per_subject)

    __hash__ = None  # type: ignore[assignment]

    def __repr__(self) -> str:
        # The counts, not one number per subject
        return (
            f"BalanceProfile(n_subjects={self.n_subjects}, "
            f"subject_counts={self.subject_counts})"
        )
