"""Standardized object to feed to estimators and resamplers."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ...array_utils import category_counts
from ...contracts import MIN_RATERS
from .nij_matrix import NijMatrix
from .weights import Weights

_ERROR_PREFIX = "[EstimatorInput] Error"


@dataclass(frozen=True, eq=False, kw_only=True)
class EstimatorInput:
    """
    I am everything a coefficient needs to be computed, in one object. A
    numpy array of category positions, the number of categories they index
    into, and, when the coefficient accepts them, the weights (how far apart
    those categories are). I exist so that those three cannot be separated.

    This abstraction serves to prevent a possible bug: if K were read off the
    data instead of carried alongside, a bootstrap draw that happens to miss a
    rare category would be computed against a smaller K than the rating task
    had, and AC1 and Brennan-Prediger, whose chance terms count categories,
    would move from bootstrap-draw to draw for no reason but which categories
    the draw happened to contain.

    I check almost nothing. Shape, dtype, that the weights match K. All are
    O(1) cost. I never look at my contents: ``Ratings`` checked every value
    against the categories once, at the boundary, and a draw taken from a
    validated array is valid by construction. Every check reads only my shape
    and dtype, so I cost the same whatever the data size.

    I hold no names. A rater is a column index and a category is a position;
    what either is called matters only when a result is rendered, which is the
    analyzer's job and happens once.

    Attributes
    ----------
    category_index : np.ndarray
        (n_subjects, n_raters) integers. Each entry is a position in the
        rating task's categories, or EMPTY.
    n_categories : int
        K. From the semantics, never inferred from the array.
    weights : Weights | None
        The weights, or None for unweighted (identity). None must still be
        passed: I have no defaults. It lets a coefficient skip the weighted
        sum over every pair of categories, which identity weights would
        only multiply by ones.
    subject_ids : np.ndarray | None
        A numpy array of length n_subjects, holding one label per row, or
        None. Nothing in the package passes them today; the field is for work
        that needs to know which rows are the same subject. None means the
        builder chose not to carry them, not that the data lacks them.

    Examples
    --------
    >>> import numpy as np
    >>> data = EstimatorInput(
    ...     category_index=np.array([[0, 1], [1, 1]], dtype=np.int8),
    ...     n_categories=2, weights=None, subject_ids=None,
    ... )
    >>> data.n_subjects, data.n_raters, data.n_categories
    (2, 2, 2)
    >>> data.take_subjects(np.array([0, 0, 1])).n_subjects
    3
    """

    # Attributes -------------------------------------------------------------  #

    category_index: np.ndarray
    n_categories:   int
    weights:        Weights | None
    subject_ids:    np.ndarray | None

    # Constructor ------------------------------------------------------------  #

    def __post_init__(self) -> None:
        self._validate()

    def _validate(self) -> None:
        """
        Shape, dtype, and that the fields belong together. Nothing more.

        Every check is O(1): it reads ``.ndim``, ``.shape`` and ``.dtype``,
        never the array itself, so building one inside a resampling loop is
        cheap.
        """
        index = self.category_index

        if not isinstance(index, np.ndarray):
            raise TypeError(
                f"{_ERROR_PREFIX}: category_index must be a numpy array, got "
                f"{type(index).__name__}."
            )

        if index.ndim != 2:
            raise ValueError(
                f"{_ERROR_PREFIX}: category_index must be 2-dimensional, "
                f"one row per subject and one column per rater, got shape "
                f"{index.shape}."
            )

        if index.dtype.kind not in "iu":
            raise TypeError(
                f"{_ERROR_PREFIX}: category_index must hold integers, got "
                f"dtype {index.dtype}. Category names are resolved to "
                f"positions by the cleaner."
            )

        if index.shape[1] < MIN_RATERS:
            raise ValueError(
                f"{_ERROR_PREFIX}: needs at least {MIN_RATERS} rater columns, "
                f"got {index.shape[1]}. Agreement is undefined for a single "
                f"rater."
            )

        if isinstance(self.n_categories, bool) or not isinstance(
            self.n_categories, (int, np.integer)
        ):
            raise TypeError(
                f"{_ERROR_PREFIX}: n_categories must be an integer, got "
                f"{type(self.n_categories).__name__}."
            )

        if self.n_categories < 2:
            raise ValueError(
                f"{_ERROR_PREFIX}: n_categories must be at least 2, got "
                f"{self.n_categories}. A single category cannot produce "
                f"agreement or disagreement."
            )

        if self.weights is not None:
            if not isinstance(self.weights, Weights):
                raise TypeError(
                    f"{_ERROR_PREFIX}: weights must be a Weights or None, got "
                    f"{type(self.weights).__name__}. Build one with "
                    f"Weights.quadratic(k), Weights.linear(k), or from a "
                    f"matrix directly."
                )
            if self.weights.n_categories != self.n_categories:
                raise ValueError(
                    f"{_ERROR_PREFIX}: weights cover "
                    f"{self.weights.n_categories} categor(ies) but "
                    f"n_categories is {self.n_categories}. Weights and K that "
                    f"disagree usually mean they came from different category "
                    f"sets."
                )

        if self.subject_ids is not None:
            if len(self.subject_ids) != index.shape[0]:
                raise ValueError(
                    f"{_ERROR_PREFIX}: given {len(self.subject_ids):,} subject "
                    f"id(s) for {index.shape[0]:,} row(s). Give one id per "
                    f"row, or None."
                )

    # Public API -------------------------------------------------------------  #

    @property
    def n_subjects(self) -> int:
        """Rows: one per subject."""
        return int(self.category_index.shape[0])

    @property
    def n_raters(self) -> int:
        """Columns: one per rater."""
        return int(self.category_index.shape[1])

    @property
    def is_weighted(self) -> bool:
        """Whether the weights are anything but identity."""
        return self.weights is not None and not self.weights.is_identity

    @property
    def nij(self) -> NijMatrix:
        """
        The counts matrix: how many raters put each subject in each category.

        What every coefficient that treats raters as interchangeable reads.
        Computed when asked rather than stored: a pairwise coefficient never
        uses it, and each bootstrap draw is converted once, by the
        coefficient that reads it, so a cache would save nothing.

        **The conversion only runs one way.** Count matrices have no rater
        information so you cannot build back the category_index.
        """
        return NijMatrix(matrix=category_counts(self.category_index, self.n_categories))

    def take_subjects(self, rows: np.ndarray) -> EstimatorInput:
        """
        A new EstimatorInput with the given rows, carrying K and weights.

        The resampling primitive: ``rows`` may repeat an index, as a draw
        with replacement does. Whole subject rows are drawn, so each
        subject's ratings stay together.

        Numpy's fancy indexing always copies, so the new array shares no
        memory with this one and a draw cannot disturb what it was drawn
        from. Subject ids come along when this input carries them.
        """
        return EstimatorInput(
            category_index = self.category_index[rows],
            n_categories   = self.n_categories,
            weights        = self.weights,
            subject_ids    = (
                None if self.subject_ids is None else self.subject_ids[rows]
            ),
        )

    def select_raters(self, keep: np.ndarray) -> EstimatorInput:
        """
        A new EstimatorInput with the given rater columns.

        For pairs and subsets of raters: Light's kappa, the individual-marginal
        pairs, and the pairwise and subset permutation analyses. What comes
        back may not be balanced, and on sparse data may hold subjects with
        too few ratings to count. That is not checked here: the caller knows
        whether it matters and reports how much survived.
        """
        return EstimatorInput(
            category_index = self.category_index[:, keep],
            n_categories   = self.n_categories,
            weights        = self.weights,
            subject_ids    = self.subject_ids,
        )

    # Comparison and display -------------------------------------------------  #

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, EstimatorInput):
            return NotImplemented
        if self.n_categories != other.n_categories:
            return False
        if not np.array_equal(self.category_index, other.category_index):
            return False
        if (self.weights is None) != (other.weights is None):
            return False
        if self.weights is not None and self.weights != other.weights:
            return False
        if (self.subject_ids is None) != (other.subject_ids is None):
            return False
        return self.subject_ids is None or np.array_equal(
            self.subject_ids, other.subject_ids
        )

    __hash__ = None  # type: ignore[assignment]

    def __repr__(self) -> str:
        parts = [
            f"{self.n_subjects:,} x {self.n_raters}",
            f"K={self.n_categories}",
        ]
        if self.is_weighted:
            parts.append("weighted")
        if self.subject_ids is not None:
            parts.append("with ids")
        return f"EstimatorInput({', '.join(parts)})"
