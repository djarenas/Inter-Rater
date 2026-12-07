"""Weights for ordinal data: how much each disagreement costs."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

_ERROR_PREFIX = "[Weights] Error"

_KINDS = ("identity", "linear", "quadratic", "custom")


def check_weights(
    weights_type: str,
    weight_matrix: list[list[float]] | None,
    accepts_weights: bool,
    error_prefix: str,
) -> None:
    """
    Check that a weighting is stated, matches its matrix, and is allowed.

    A result records its weighting as weights_type and weight_matrix, in
    plain types. This checks such a record against the kinds ``Weights``
    defines, so PanelResult and HypothesisTestResult, which both record one,
    use the same rule without depending on each other.

    Parameters
    ----------
    weights_type : str
        "identity" (unweighted), "linear", "quadratic" or "custom".
    weight_matrix : list[list[float]] | None
        The matrix used; None exactly when weights_type is "identity".
    accepts_weights : bool
        Whether the coefficient has a weighted form. If not, weights_type
        must be "identity".
    error_prefix : str
        The calling class's error prefix, e.g. "[PanelResult] Error".

    Raises
    ------
    TypeError
        If weights_type is not a str.
    ValueError
        If weights_type is unknown, does not match weight_matrix, names a
        weighting the coefficient has no form for, or the matrix is not
        square.
    """
    if not isinstance(weights_type, str):
        raise TypeError(
            f"{error_prefix}: weights_type must be str, "
            f"got {type(weights_type).__name__}"
        )
    if weights_type not in _KINDS:
        raise ValueError(
            f"{error_prefix}: weights_type must be one of "
            f"{list(_KINDS)}, got '{weights_type}'"
        )
    if (weights_type == "identity") != (weight_matrix is None):
        raise ValueError(
            f"{error_prefix}: weight_matrix must be None exactly when "
            f"weights_type is 'identity' (unweighted); got weights_type "
            f"'{weights_type}' with "
            f"{'no matrix' if weight_matrix is None else 'a matrix'}"
        )
    if weight_matrix is not None:
        matrix = np.asarray(weight_matrix, dtype=float)
        if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
            raise ValueError(
                f"{error_prefix}: weight_matrix must be square, "
                f"got shape {matrix.shape}"
            )
    if weights_type != "identity" and not accepts_weights:
        raise ValueError(
            f"{error_prefix}: this coefficient has no weighted form, so "
            f"weights_type must be 'identity', got '{weights_type}'"
        )


@dataclass(frozen=True, eq=False, kw_only=True)
class Weights:
    """
    I hold weights as a standardized object. Weight quantities tell you how
    close some categories are to each other, and help coefficients decide
    how much partial credit to give for disagreements.

    I hold the data as a numpy array of size K by K. Entry (i, j) is the
    credit given when one rater says category i and another says category j:
    1.0 for the same category, 0.0 for maximally different, something between
    for a disagreement that is only partly wrong.

    Unweighted agreement needs no separate object: it is me with an identity
    matrix, where every disagreement costs everything. The coefficient
    functions take a shorter route when the weights are None or identity,
    with the same result.

    I depart from the identity matrix when the categories are ordered or
    otherwise have a notion of distance. 'cat', 'dog' and 'car' can be given
    weights saying the first two are closer. Another example would be
    'invasive carcinoma', 'carcinoma in situ', and 'healthy'.

    There are different ways to express the distance idea, saved as my
    ``kind``: identity, linear, quadratic or custom. I keep it so that a
    report can say how a coefficient was weighted, not just that it was.

    Attributes
    ----------
    matrix : np.ndarray
        K x K floats in [0, 1], symmetric, with 1.0 on the diagonal.
    kind : str
        How the matrix was made: identity, linear, quadratic or custom.

    Examples
    --------
    >>> w = Weights.quadratic(3)
    >>> w.matrix[0].round(3).tolist()
    [1.0, 0.75, 0.0]
    >>> Weights.identity(3).is_identity
    True
    """

    # Attributes ---------------------------------------------------------  #

    matrix: np.ndarray
    kind:   str

    # Constructor --------------------------------------------------------  #

    def __post_init__(self) -> None:
        object.__setattr__(self, "matrix", np.asarray(self.matrix, dtype=np.float64))
        self._validate()

    def _validate(self) -> None:
        matrix = self.matrix

        if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
            raise ValueError(
                f"{_ERROR_PREFIX}: matrix must be square, one row and one "
                f"column per category, got shape {matrix.shape}."
            )

        if matrix.shape[0] < 2:
            raise ValueError(
                f"{_ERROR_PREFIX}: needs at least 2 categories, got "
                f"{matrix.shape[0]}."
            )

        if not np.allclose(matrix, matrix.T):
            raise ValueError(
                f"{_ERROR_PREFIX}: matrix must be symmetric. How much a "
                f"disagreement costs cannot depend on which rater is named "
                f"first."
            )

        if not np.allclose(np.diag(matrix), 1.0):
            raise ValueError(
                f"{_ERROR_PREFIX}: matrix must have 1.0 on the diagonal: a "
                f"category agrees perfectly with itself. Got "
                f"{np.diag(matrix).round(3).tolist()}."
            )

        if matrix.min() < 0.0 or matrix.max() > 1.0:
            raise ValueError(
                f"{_ERROR_PREFIX}: matrix must lie in [0, 1], where 1.0 is "
                f"full credit and 0.0 is none. Got range "
                f"[{matrix.min():.3f}, {matrix.max():.3f}]. If you have "
                f"distances rather than credits, subtract them from 1 after "
                f"scaling."
            )

        if self.kind not in _KINDS:
            raise ValueError(
                f"{_ERROR_PREFIX}: kind must be one of {list(_KINDS)}, got "
                f"{self.kind!r}."
            )

    # Class methods ------------------------------------------------------  #

    @classmethod
    def identity(cls, n_categories: int) -> Weights:
        """
        Every disagreement costs everything. The unweighted case.
        """
        return cls(matrix=np.eye(n_categories), kind="identity")

    @classmethod
    def linear(cls, n_categories: int) -> Weights:
        """
        Credit falls in proportion to how far apart two categories sit.

        For an ordered scale only: position is taken to be rank, so categories
        one step apart are treated as more alike than categories three steps
        apart. Penalises distance evenly; quadratic penalises small distances
        less and large ones more. Neither is more correct, and the choice
        changes the coefficient.
        """
        rank     = np.arange(n_categories)
        distance = np.abs(rank[:, None] - rank[None, :]).astype(np.float64)
        return cls(matrix=1.0 - distance / distance.max(), kind="linear")

    @classmethod
    def quadratic(cls, n_categories: int) -> Weights:
        """
        Credit falls with the square of the distance between categories.

        Gives adjacent categories more credit than linear weighting does: on
        a four-point scale, neighbours keep 0.89 of their credit against 0.67.
        """
        rank     = np.arange(n_categories)
        distance = np.abs(rank[:, None] - rank[None, :]).astype(np.float64) ** 2
        return cls(matrix=1.0 - distance / distance.max(), kind="quadratic")

    @classmethod
    def build_from_categories(cls, categories) -> Weights | None:
        """
        The weights a rating task declares, read from its categories.

        The semantics is the one place weights are declared. Unordered
        categories declare none, so this returns None, the package's way of
        saying unweighted. Ordered categories give linear or quadratic weights
        by rank; weighted categories give their own matrix.

        Parameters
        ----------
        categories : Categories
            Usually ``ratings.semantics.categories``.

        Returns
        -------
        Weights | None
            None for unordered categories, otherwise the declared weights,
            with ``kind`` set to 'linear', 'quadratic' or 'custom'.
        """
        from ...semantics.categories import OrderedCategories, WeightedCategories

        if isinstance(categories, OrderedCategories):
            return cls(matrix=categories.weight_matrix(), kind=categories.weighting)
        if isinstance(categories, WeightedCategories):
            return cls(matrix=categories.weight_matrix(), kind="custom")
        return None

    # Public API ---------------------------------------------------------  #

    @property
    def n_categories(self) -> int:
        """K: one row and one column per category."""
        return int(self.matrix.shape[0])

    @property
    def is_identity(self) -> bool:
        """Whether these weights leave a coefficient unweighted."""
        return bool(np.allclose(self.matrix, np.eye(self.n_categories)))

    # Comparison and display ---------------------------------------------  #

    def __eq__(self, other: object) -> bool:
        """
        Equal when the matrices are equal. ``kind`` is not compared: equal
        matrices give equal coefficients, and for two categories the linear
        and quadratic matrices are the same.
        """
        if not isinstance(other, Weights):
            return NotImplemented
        return np.array_equal(self.matrix, other.matrix)

    __hash__ = None  # type: ignore[assignment]
