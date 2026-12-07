"""The counts matrix: how many raters chose each category per subject."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

_NIJ_ERROR = "[NijMatrix] Error"


@dataclass(frozen=True, eq=False, kw_only=True)
class NijMatrix:
    """
    I am the counts matrix: category tallies per subject.

    One row per subject, one column per category. Entry (i, j) is how many
    raters chose category j for subject i. Rater identity is discarded; only
    counts remain.

    Coefficients take an EstimatorInput and convert it to me
    (``EstimatorInput.nij``) when they need counts: the group coefficients'
    parts (Po, Pe, Do, De) and Conger's observed agreement read me. Cohen's
    kappa never does; it reads the two rater columns directly.

    I allow rows with fewer than two ratings. Pairs, subsets and resampling
    draws build me from part of the data, and a subject can keep only one
    rating there. Data coming in from outside is held to two ratings per
    subject by Ratings, not by me.

    Attributes
    ----------
    matrix : np.ndarray
        A numpy array of shape (n_subjects, n_categories), non-negative
        counts. Any integer type is accepted and stored as my own int64
        copy: unsigned counts would wrap on subtraction (0 - 1 is not -1),
        and a later edit to the caller's array must not reach me.
    """

    matrix: np.ndarray

    def __post_init__(self) -> None:
        """Validate the counts matrix, then keep my own int64 copy of it."""
        m = np.asarray(self.matrix)
        if m.ndim != 2:
            raise ValueError(
                f"{_NIJ_ERROR}: matrix must be 2-dimensional "
                f"(subjects × categories), got shape {m.shape}."
            )

        if m.dtype.kind not in "iu":
            raise TypeError(
                f"{_NIJ_ERROR}: matrix must hold integers (counts), got dtype {m.dtype}."
            )

        if (m < 0).any():
            raise ValueError(f"{_NIJ_ERROR}: counts cannot be negative.")

        object.__setattr__(self, "matrix", np.array(m, dtype=np.int64, copy=True))

    def to_dataframe(self):
        """
        Return the counts matrix as a bare pandas DataFrame. No column names,
        no index names -- just the raw integer counts, so the caller gets a
        clean numeric frame without metadata.

        Returns
        -------
        pd.DataFrame
            Shape (n_subjects, n_categories), values are counts.
        """
        import pandas as pd

        return pd.DataFrame(self.matrix)

    @property
    def n_subjects(self) -> int:
        """Number of subjects."""
        return int(self.matrix.shape[0])

    @property
    def n_categories(self) -> int:
        """Number of categories."""
        return int(self.matrix.shape[1])

    @property
    def n_per_subject(self) -> np.ndarray:
        """
        Number of raters per subject.

        Returns array of shape (n_subjects,) where element i is the sum of
        counts across categories for subject i (total raters for that subject).
        """
        return np.sum(self.matrix, axis=1)

    @classmethod
    def build_from_dataframe(cls, df) -> NijMatrix:
        """
        Build NijMatrix from a pandas DataFrame.

        Parameters
        ----------
        df : pd.DataFrame
            Shape (n_subjects, n_categories), values are counts.
            Row index: subject identifiers (for reference only).
            Column names: category labels (for reference only).
            All values must be non-negative integers, held in an integer
            dtype: a float column is refused even if its values are whole.

        Returns
        -------
        NijMatrix
            Instance created from df.to_numpy() (the underlying numpy array).

        Raises
        ------
        TypeError
            If df is not a pandas DataFrame, or does not hold integers.
        ValueError
            If df contains negative values.
        """
        import pandas as pd

        if not isinstance(df, pd.DataFrame):
            raise TypeError(
                f"{_NIJ_ERROR}: df must be a pandas DataFrame, "
                f"got {type(df).__name__}."
            )

        # Uncast, so that __post_init__ refuses non-integers rather than a
        # cast silently truncating them (1.5 would become 1)
        matrix = df.to_numpy()

        # Create and return NijMatrix (validation happens in __post_init__)
        return cls(matrix=matrix)
