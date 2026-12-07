"""What a rater was allowed to say, and how far apart those answers are."""

from __future__ import annotations

import inspect
from abc import ABC, abstractmethod
from pathlib import Path

import numpy as np

from ..contracts import INDEX_DTYPE
from ..yaml_utils import refuse_unknown_keys

_MIN_CATEGORIES = 2

# Ratings store a category's position in INDEX_DTYPE, so a position must fit
_MAX_CATEGORIES = int(np.iinfo(INDEX_DTYPE).max)


class Categories(ABC):
    """
    I am the set of responses a rater was allowed to give.

    I am the rating task's design. I list what was offered to the raters,
    instead of what was chosen. If I name five grades and nobody earned a D, I still
    have five categories, because the raters could have said D and did not. This is
    relevant for coefficients whose chance term divides by the number of categories.

    I own K. The package is designed so that nothing else infers K. K is the
    study designer's choice, set in the semantics. It also keeps K fixed
    when a bootstrap draw happens to miss a category.

    I hold no ratings and do no counting. A name's position in ``names`` is
    the integer a ratings array stores.

    Attributes
    ----------
    names : tuple[str, ...]
        The allowed responses, in encoding order: position i is code i.
        Stored as text, because ratings are matched as strings, so YAML's
        unquoted ``1`` and ``-1`` become ``'1'`` and ``'-1'``. Booleans are
        refused: YAML reads unquoted yes/no as True/False.
    labels : dict[str, str]
        Optional display names. Cosmetic; never used in arithmetic.
    """

    # Attributes -------------------------------------------------------------  #

    names:  tuple[str, ...]
    labels: dict[str, str]

    # Constructor ------------------------------------------------------------  #

    def __init__(
        self,
        names:  object,
        labels: dict[str, str] | None = None,
    ) -> None:
        self.names  = tuple(_as_name(n, self._error_prefix) for n in names)
        self.labels = {
            _as_name(k, self._error_prefix): v
            for k, v in dict(labels or {}).items()
        }
        self._validate()

    @property
    def _error_prefix(self) -> str:
        """
        The start of every error, naming the class, as in
        ``[OrderedCategories] Error``.
        """
        return _prefix(type(self).__name__)

    def _validate(self) -> None:
        """Every check on the values. Subclasses extend it, never replace it."""
        prefix = self._error_prefix

        if len(self.names) < _MIN_CATEGORIES:
            raise ValueError(
                f"{prefix}: names needs at least {_MIN_CATEGORIES} categories, "
                f"got {len(self.names)}. A single category cannot produce "
                f"agreement or disagreement."
            )

        if len(self.names) > _MAX_CATEGORIES:
            raise ValueError(
                f"{prefix}: names supports at most {_MAX_CATEGORIES} "
                f"categories, got {len(self.names)}. Ratings store each "
                f"category's position as {INDEX_DTYPE}, which cannot hold a "
                f"larger one."
            )

        seen: set[str] = set()
        dupes = [n for n in self.names if n in seen or seen.add(n)]
        if dupes:
            raise ValueError(
                f"{prefix}: names contains {len(dupes)} duplicate entr(ies) "
                f"(e.g. {dupes[:3]}). Position is the integer encoding, so a "
                f"duplicate would make two codes mean the same thing."
            )

        unknown = sorted(set(self.labels) - set(self.names))
        if unknown:
            raise ValueError(
                f"{prefix}: labels names {len(unknown)} categor(ies) that are "
                f"not in this set (e.g. {unknown[:3]}). Add them to names, or "
                f"drop them from labels."
            )

    # Public API -------------------------------------------------------------  #

    @property
    def n_categories(self) -> int:
        """K. What the raters could have said."""
        return len(self.names)

    def index_of(self, category: str) -> int:
        """The integer a ratings array stores for ``category``."""
        try:
            return self.names.index(category)
        except ValueError:
            raise KeyError(
                f"{self._error_prefix}: no category {category!r}. Known: "
                f"{list(self.names)}."
            ) from None

    def label_for(self, category: str) -> str:
        """Display name, falling back to the category itself."""
        return self.labels.get(category, category)

    def to_dict(self) -> dict:
        """
        The categories as a plain dict: kind, names, and labels if any.

        ``build_categories`` on this dict gives back equal categories. The
        cleaning report uses it to write the declared and effective
        semantics. Subclasses add their own keys (weighting, weights).
        """
        spec: dict = {"kind": self._KIND, "names": list(self.names)}
        if self.labels:
            spec["labels"] = dict(self.labels)
        return spec

    def __eq__(self, other: object) -> bool:
        """
        Equal when the other object is the same class with the same names.

        Child classes may hold more and extend; they would use this method
        in the base class as well.

        Labels are cosmetic and not compared.
        """
        if not isinstance(other, Categories):
            return NotImplemented
        return type(self) is type(other) and self.names == other.names

    __hash__ = None  # type: ignore[assignment]

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(\n"
            f"    n_categories = {self.n_categories}\n"
            f"    names        = {list(self.names)}\n"
            f")"
        )


class UnorderedCategories(Categories):
    """
    I am categories with no ranking and no notion of distance.

    Nominal. For example, 'include', 'unsure' and 'exclude' are three different answers,
    and nothing in me says 'unsure' sits between the other two. Use
    OrderedCategories if the order should count.

    I inherit names and labels from Categories.

    Every disagreement I describe is equally wrong, which is what unweighted
    kappa already computes. A weightable coefficient given unordered
    categories computes its unweighted form and reports it as unweighted.

    Attributes
    ----------
    names : tuple[str, ...]
        The allowed responses, in encoding order: position i is code i
        (from Categories).
    labels : dict[str, str]
        Optional display names. Cosmetic; never used in arithmetic (from
        Categories).
    """

    _KIND = "unordered"

    names:  tuple[str, ...]
    labels: dict[str, str]


class DistanceCategories(Categories, ABC):
    """
    I am categories with a distance between every pair.

    I inherit names and labels from Categories.

    My children get the distances from rank (OrderedCategories) or from a
    matrix you supply (WeightedCategories). Both give a K x K matrix of
    agreement weights, 1.0 on the diagonal and falling towards 0.0 as
    categories grow further apart, so a weighted coefficient can take either.

    Attributes
    ----------
    names : tuple[str, ...]
        The allowed responses, in encoding order: position i is code i
        (from Categories).
    labels : dict[str, str]
        Optional display names. Cosmetic; never used in arithmetic (from
        Categories).
    """

    @abstractmethod
    def weight_matrix(self) -> np.ndarray:
        """
        (K, K) float. Agreement weight between every pair of categories.

        1.0 means indistinguishable, 0.0 means maximally different. The
        diagonal is 1.0 and the matrix is symmetric: how wrong a disagreement
        is does not depend on which rater said which.
        """


class OrderedCategories(DistanceCategories):
    """
    I am categories on a ranked scale, and I derive distance from position.

    I inherit names and labels from Categories, through DistanceCategories.

    Adjacent categories are more alike than distant ones.

    I compute weights from rank distance, either linearly or quadratically.
    Quadratic penalises small rank distances less and large ones more;
    linear penalises distance evenly. Although I default to quadratic, neither choice is more correct,
    and interrater offers only these two.

    The choice changes the coefficient and ought to appear in a methods section.

    Attributes
    ----------
    names : tuple[str, ...]
        The allowed responses, in encoding order: position i is code i
        (from Categories).
    labels : dict[str, str]
        Optional display names. Cosmetic; never used in arithmetic (from
        Categories).
    weighting : str
        'linear' or 'quadratic'. How rank distance becomes disagreement.
    """

    _KIND = "ordered"

    names:     tuple[str, ...]
    labels:    dict[str, str]
    weighting: str

    _ALLOWED = ("linear", "quadratic")

    def __init__(
        self,
        names:     object,
        weighting: str = "quadratic",
        labels:    dict[str, str] | None = None,
    ) -> None:
        self.weighting = weighting
        super().__init__(names, labels)

    def _validate(self) -> None:
        super()._validate()

        if self.weighting not in self._ALLOWED:
            raise ValueError(
                f"{self._error_prefix}: weighting must be one of "
                f"{list(self._ALLOWED)}, got {self.weighting!r}. Linear "
                f"penalises rank distance evenly; quadratic penalises small "
                f"distances less and large ones more. The choice changes the "
                f"coefficient."
            )

    def to_dict(self) -> dict:
        spec = super().to_dict()
        spec["weighting"] = self.weighting
        return spec

    def __eq__(self, other: object) -> bool:
        """Also compares weighting: it changes every distance."""
        same = super().__eq__(other)
        if same is not True:
            return same
        return self.weighting == other.weighting

    __hash__ = None  # type: ignore[assignment]

    def weight_matrix(self) -> np.ndarray:
        n_categories = self.n_categories
        rank         = np.arange(n_categories)
        distance     = np.abs(rank[:, None] - rank[None, :]).astype(np.float64)
        if self.weighting == "quadratic":
            distance = distance ** 2
        return 1.0 - distance / distance.max()


class WeightedCategories(DistanceCategories):
    """
    I am categories with distances supplied outright.

    I inherit names and labels from Categories, through DistanceCategories.

    I do not require a ranking. 'cat' and 'dog' may be closer to each other
    than either is to 'car' without any of the three being greater or less than
    another, and no ordered scale can express that.

    Use me when the similarity you mean cannot be recovered from an order:
    grouped diagnoses, a coding frame where two labels are near-synonyms, or a
    scale whose steps are uneven. Otherwise use OrderedCategories, which
    needs no matrix.

    Attributes
    ----------
    names : tuple[str, ...]
        The allowed responses, in encoding order: position i is code i
        (from Categories).
    labels : dict[str, str]
        Optional display names. Cosmetic; never used in arithmetic (from
        Categories).
    weights : np.ndarray
        (K, K) float. Symmetric, 1.0 on the diagonal, entries in [0, 1].
    """

    _KIND = "weighted"

    names:   tuple[str, ...]
    labels:  dict[str, str]
    weights: np.ndarray

    def __init__(
        self,
        names:   object,
        weights: np.ndarray,
        labels:  dict[str, str] | None = None,
    ) -> None:
        self.weights = np.asarray(weights, dtype=np.float64)
        super().__init__(names, labels)

    def _validate(self) -> None:
        super()._validate()

        prefix       = self._error_prefix
        n_categories = self.n_categories

        if self.weights.shape != (n_categories, n_categories):
            raise ValueError(
                f"{prefix}: weights must be ({n_categories}, {n_categories}) "
                f"to match its {n_categories} categories, got "
                f"{self.weights.shape}."
            )
        if not np.allclose(self.weights, self.weights.T):
            raise ValueError(
                f"{prefix}: weights must be symmetric. How wrong a disagreement "
                f"is cannot depend on which rater said which."
            )
        if not np.allclose(np.diag(self.weights), 1.0):
            raise ValueError(
                f"{prefix}: weights must have 1.0 on the diagonal: a category "
                f"agrees perfectly with itself. Got "
                f"{np.diag(self.weights).round(3).tolist()}."
            )
        if self.weights.min() < 0.0 or self.weights.max() > 1.0:
            raise ValueError(
                f"{prefix}: weights must lie in [0, 1], where 1.0 is "
                f"indistinguishable and 0.0 maximally different. Got range "
                f"[{self.weights.min():.3f}, {self.weights.max():.3f}]. If you "
                f"have distances rather than similarities, subtract them from "
                f"1 after scaling to [0, 1]."
            )

    def to_dict(self) -> dict:
        """
        Adds the matrix as nested lists of floats, so the dict can be
        written to YAML.
        """
        spec = super().to_dict()
        spec["weights"] = [[float(x) for x in row] for row in self.weights]
        return spec

    def __eq__(self, other: object) -> bool:
        """Also compares the matrix."""
        same = super().__eq__(other)
        if same is not True:
            return same
        return bool(np.array_equal(self.weights, other.weights))

    __hash__ = None  # type: ignore[assignment]

    def weight_matrix(self) -> np.ndarray:
        return self.weights


# Names -----------------------------------------------------------------------  #

def _as_name(value: object, prefix: str) -> str:
    """
    A category name as text.

    Numbers become their text, so YAML's unquoted ``1`` and ``-1`` mean the
    ``'1'`` and ``'-1'`` a ratings file holds. Booleans are refused: YAML turns
    unquoted ``yes``, ``no``, ``on`` and ``off`` into True and False, and the
    original word cannot be recovered from that. Anything else is refused too.

    Raises ValueError, not TypeError, because ``build_categories`` reads a
    TypeError from a constructor as a misspelt key.
    """
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(
            f"{prefix}: category name {value!r} is a boolean. YAML reads "
            f"unquoted yes/no/on/off as True/False; quote the names, e.g. "
            f"['yes', 'no']."
        )
    if isinstance(value, str):
        return value
    if isinstance(value, (int, float, np.integer, np.floating)):
        return str(value)
    raise ValueError(
        f"{prefix}: category name {value!r} must be text or a number, got "
        f"{type(value).__name__}."
    )


# Factory ---------------------------------------------------------------------  #

_KINDS = {
    cls._KIND: cls
    for cls in (UnorderedCategories, OrderedCategories, WeightedCategories)
}
"""Built from each class's own token, so ``kind`` has one definition."""


def _prefix(owner: str) -> str:
    """The package's error prefix for ``owner``: ``[owner] Error``."""
    return f"[{owner}] Error"


_BUILD_ERROR_PREFIX = _prefix("build_categories")


def build_categories(
    spec: dict, base_dir: str | Path | None = None
) -> Categories:
    """
    Build the right Categories from a plain mapping, as parsed from YAML.

    ``kind`` selects the class; the remaining keys are its arguments. Kept here
    rather than with the config that calls it, because this is the module that
    knows what subclasses exist.

    A ``weighted`` scheme may give its matrix inline as ``weights`` or in a
    separate YAML file as ``weights_file``, never both. A relative
    ``weights_file`` is read from ``base_dir``, which ``RatingsSemantics``
    sets to the folder of the semantics file; without one, from the current
    working directory.

    Examples
    --------
    >>> build_categories({"kind": "unordered", "names": ["yes", "no"]})
    UnorderedCategories(
        n_categories = 2
        names        = ['yes', 'no']
    )
    """
    spec = dict(spec)
    kind = spec.pop("kind", None)
    if kind not in _KINDS:
        raise ValueError(
            f"{_BUILD_ERROR_PREFIX}: categories.kind must be one of {sorted(_KINDS)}, got {kind!r}. "
            f"Use 'unordered' for a nominal scheme, 'ordered' for a ranked "
            f"scale, or 'weighted' to supply a similarity matrix directly."
        )
    if "names" not in spec:
        raise KeyError(
            f"{_BUILD_ERROR_PREFIX}: categories of kind {kind!r} needs 'names': the responses a rater "
            f"was allowed to give, in encoding order."
        )
    if "weights_file" in spec:
        spec["weights"] = _load_weights_file(
            spec.pop("weights_file"), spec, kind, base_dir
        )
    # Each kind takes what its constructor takes: names and labels, plus
    # weighting (ordered) or weights (weighted).
    category_cls = _KINDS[kind]
    valid = set(inspect.signature(category_cls.__init__).parameters) - {"self"}
    refuse_unknown_keys(spec, valid, category_cls.__name__)
    return category_cls(**spec)


def _load_weights_file(
    file: str | Path, spec: dict, kind: str, base_dir: str | Path | None
) -> list:
    """
    Read a weighted scheme's matrix from its own YAML file.

    The file holds exactly ``names`` and ``matrix``. The names are there so
    that the matrix cannot be read against the wrong categories: a bare matrix
    depends on row order, and reordering the categories in the semantics would
    otherwise move every weight onto the wrong pair without an error.

    Returns the matrix as parsed. ``WeightedCategories`` then validates it
    exactly as it would an inline one.
    """
    import yaml

    if kind != "weighted":
        raise ValueError(
            f"{_BUILD_ERROR_PREFIX}: categories.weights_file is only allowed with kind 'weighted', "
            f"got kind {kind!r}. An ordered scale derives its weights from "
            f"'weighting'; an unordered one has none."
        )
    if "weights" in spec:
        raise ValueError(
            f"{_BUILD_ERROR_PREFIX}: categories gives both 'weights' and "
            f"'weights_file'. Give the matrix in one place only."
        )

    path = Path(file)
    if not path.is_absolute():
        path = Path(base_dir if base_dir is not None else ".") / path
    if path.suffix.lower() not in {".yaml", ".yml"}:
        raise ValueError(
            f"{_BUILD_ERROR_PREFIX}: categories.weights_file must be a YAML file (.yaml or .yml), "
            f"got {path.name!r}."
        )

    try:
        with open(path, "r", encoding="utf-8") as handle:
            data = yaml.safe_load(handle)
    except FileNotFoundError as error:
        raise FileNotFoundError(
            f"{_BUILD_ERROR_PREFIX}: categories.weights_file not found: {path}. A relative path is "
            f"read from the folder of the semantics file."
        ) from error

    if not isinstance(data, dict) or set(data) != {"names", "matrix"}:
        found = sorted(data) if isinstance(data, dict) else type(data).__name__
        raise ValueError(
            f"{_BUILD_ERROR_PREFIX}: categories.weights_file {path} must hold exactly 'names' and "
            f"'matrix', got {found}."
        )

    file_names     = [str(n) for n in data["names"]]
    declared_names = [str(n) for n in spec["names"]]
    if file_names != declared_names:
        raise ValueError(
            f"{_BUILD_ERROR_PREFIX}: categories.weights_file {path} is written for categories "
            f"{file_names}, but the semantics declares {declared_names}. "
            f"They must match exactly, in the same order, because row and "
            f"column i of the matrix belong to category i."
        )
    return data["matrix"]
