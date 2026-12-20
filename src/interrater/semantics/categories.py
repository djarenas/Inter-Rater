"""What a rater was allowed to say, and how far apart those answers are."""

from __future__ import annotations

import inspect
from abc import ABC, abstractmethod
from collections.abc import Mapping
from pathlib import Path
from types import MappingProxyType

import numpy as np

from ..contracts import INDEX_DTYPE
from ..yaml_utils import refuse_unknown_keys

_MIN_CATEGORIES = 2

# Ratings store a category's position in INDEX_DTYPE, so a position must fit
_MAX_CATEGORIES = int(np.iinfo(INDEX_DTYPE).max)


class Categories(ABC):
    """
    I am the set of responses a rater was allowed to give.

    I am the rating task's design. I list the categories that were offered,
    instead of limiting to those that were chosen in the panel. For example,
    if a study design offers five grades to choose from, and no rater chose "D", I still
    own the five categories; this is because the raters could have said D and did not.
    This is important for archiving and computationally relevant for coefficients whose chance term
    divides by the number of categories.

    I own K, the number of categories. The package is designed so that nothing else infers K. The
    reasoning is that K should be set by the semantics, a choice by the
    designer of the study. It also keeps K fixed when a bootstrap draw
    happens to miss a category.

    I hold no ratings and do no counting. A name's position in ``names`` is the integer
    a ratings array stores; my order is in the encoding.

    I am read-only once built, so a Ratings that holds me cannot be changed
    through me. Build a new one to change me.

    Attributes
    ----------
    names:
        The allowed responses, in encoding order: position i is code i.
        Stored as text, because ratings are matched as strings, so YAML's
        unquoted ``1`` and ``-1`` become ``'1'`` and ``'-1'``. Booleans are
        refused: YAML reads unquoted yes/no as True/False.
    labels:
        Optional display names. Cosmetic; never used in arithmetic.
    """

    # Attributes -------------------------------------------------------------  #

    names:  tuple[str, ...]
    labels: Mapping[str, str]

    # Constructor ------------------------------------------------------------  #

    @property
    def _error_prefix(self) -> str:
        """``[UnorderedCategories] Error``: each kind names itself."""
        return f"[{type(self).__name__}] Error"


    def __init__(
        self,
        names:  object,
        labels: dict[str, str] | None = None,
    ) -> None:
        if isinstance(names, str):
            raise ValueError(_names_is_a_string(self._error_prefix, names))
        self.names  = tuple(_as_name(n, self._error_prefix) for n in names)
        self.labels = {
            _as_name(k, self._error_prefix): v
            for k, v in dict(labels or {}).items()
        }
        self._validate()
        self._freeze()

    def _freeze(self) -> None:
        """Read-only from here on. Subclasses freeze their own fields first."""
        self.labels = MappingProxyType(dict(self.labels))
        # Last: from here on, no attribute of mine can be set or deleted
        object.__setattr__(self, "_frozen", True)

    def __setattr__(self, attr: str, value: object) -> None:
        """Set during construction only; after it, build a new me."""
        if getattr(self, "_frozen", False):
            name = type(self).__name__
            raise AttributeError(
                f"{self._error_prefix}: {name} is read-only, so {attr} cannot "
                f"be set. Build a new {name} to change it."
            )
        object.__setattr__(self, attr, value)

    def __delattr__(self, attr: str) -> None:
        name = type(self).__name__
        raise AttributeError(
            f"{self._error_prefix}: {name} is read-only, so {attr} cannot "
            f"be deleted. Build a new {name} to change it."
        )

    def _validate(self) -> None:
        """Every check I make. Subclasses extend, never replace."""
        prefix = self._error_prefix

        if len(self.names) < _MIN_CATEGORIES:
            raise ValueError(
                f"{prefix}: needs at least {_MIN_CATEGORIES} categories, got "
                f"{len(self.names)}. A single category cannot produce "
                f"agreement or disagreement."
                + _comma_hint(self.names)
            )

        if len(self.names) > _MAX_CATEGORIES:
            raise ValueError(
                f"{prefix}: supports at most {_MAX_CATEGORIES} categories, got "
                f"{len(self.names)}. Ratings store each category's position "
                f"as {INDEX_DTYPE}, which cannot hold a larger one."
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
                f"{prefix}: labels names {len(unknown)} categor(ies) that are not "
                f"in this set (e.g. {unknown[:3]}). Add them to names, or drop "
                f"them from labels."
            )

    # Public API -------------------------------------------------------------  #

    @property
    def n_categories(self) -> int:
        """K. The number of options presented to the raters."""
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
        The function ``build_categories`` uses this method to rebuild me
        as a new object.

        The inverse of construction. It could be used to rewrite a new rating task's
        declaration. Subclasses add whatever they own.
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
    and nothing in me says 'unsure' sits between the other two (even when a human
    reading the words would assume it does). If you want that assumption in the
    arithmetic, say so with OrderedCategories.

    Every disagreement I describe is equally wrong.
    """

    _KIND = "unordered"

    names:  tuple[str, ...]
    labels: Mapping[str, str]


class DistanceCategories(Categories, ABC):
    """
    I am categories that know how wrong each disagreement is.

    My children disagree about where that knowledge comes from (derived from
    rank, or supplied outright) but both can answer the same question.

    I exist to enforce forms: a K x K matrix of
    agreement weights, 1.0 on the diagonal, falling towards 0.0 as two
    categories grow further apart.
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

    Adjacent categories are more alike than distant ones.

    I compute weights from rank distance, either linearly or quadratically.
    Linear penalises distance evenly; quadratic forgives near-misses. The choice
    changes the coefficient and ought to appear in a methods section, and as an
    object I help the configs and result objects in the interrater code keep track of
    me.

    Although I default to quadratic, this package does not take the position
    of any being more correct.

    Attributes
    ----------
    weighting:
        'linear' or 'quadratic'. How rank distance becomes disagreement.
    """

    _KIND = "ordered"

    names:     tuple[str, ...]
    labels:    Mapping[str, str]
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
                f"penalises rank distance evenly; quadratic forgives "
                f"near-misses. The choice changes the coefficient."
            )

    def to_dict(self) -> dict:
        spec = super().to_dict()
        spec["weighting"] = self.weighting
        return spec

    def __eq__(self, other: object) -> bool:
        """
        Also compares weighting.

        Names alone are not identity. Two ordered scales over the same names
        with different weighting produce different distances between every
        pair, and comparing equal would make a round trip through to_dict look
        correct while silently losing the weighting.
        """
        same = super().__eq__(other)
        if same is not True:
            return same
        return self.weighting == other.weighting

    def weight_matrix(self) -> np.ndarray:
        n_categories = self.n_categories
        rank         = np.arange(n_categories)
        distance     = np.abs(rank[:, None] - rank[None, :]).astype(np.float64)
        if self.weighting == "quadratic":
            distance = distance ** 2
        return 1.0 - distance / distance.max()


class WeightedCategories(DistanceCategories):
    """
    I am categories with distances supplied outright, instead of inferred.

    For example, 'cat' and 'dog' may be closer to each other
    than either is to 'car'.

    Use me when the similarity you mean cannot be recovered from an order:
    grouped diagnoses, a coding frame where two labels are near-synonyms, or a
    scale whose steps are genuinely uneven. Otherwise OrderedCategories is
    fewer numbers to get wrong.

    Attributes
    ----------
    weights:
        (K, K) float. Symmetric, 1.0 on the diagonal, entries in [0, 1].
    """

    _KIND = "weighted"

    names:   tuple[str, ...]
    labels:  Mapping[str, str]
    weights: np.ndarray

    def __init__(
        self,
        names:   object,
        weights: np.ndarray,
        labels:  dict[str, str] | None = None,
    ) -> None:
        # A copy, so a later edit to the caller's array cannot reach mine
        self.weights = np.array(weights, dtype=np.float64)
        super().__init__(names, labels)

    def _freeze(self) -> None:
        self.weights.flags.writeable = False
        super()._freeze()

    def _validate(self) -> None:
        super()._validate()

        prefix = self._error_prefix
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
        Includes the whole matrix, as nested lists.

        Verbose -- K rows of K floats -- but there is no shorthand to emit. A
        matrix that could be derived from a rule would have been an
        OrderedCategories.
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

    def weight_matrix(self) -> np.ndarray:
        return self.weights


# Names -----------------------------------------------------------------------  #

def _names_is_a_string(prefix: str, names: str) -> str:
    """
    The error for ``names`` given as one string, not a list.

    A string is never split into names, at commas or anywhere else: a name
    may contain a comma, and splitting would silently make categories nobody
    declared. When splitting at commas gives two names or more, the message
    offers that list as a guess; a single name cannot be one, so then it only
    shows the form.
    """
    text = names.strip()
    quoted = text.startswith("[") and text.endswith("]")
    if quoted:
        text = text[1:-1]
    parts = [p.strip() for p in text.split(",") if p.strip()]
    if len(parts) >= _MIN_CATEGORIES:
        fix = f"Did you mean {_as_list(parts)}?"
    else:
        fix = f'Write each name as its own item, such as {_as_list(["x", "y"])}.'
    if quoted:
        fix += " It looks like a list inside quotes: remove the quotes."
    return (
        f"{prefix}: names must be a list, got the string {names!r}. {fix} In "
        f"interrater's YAMLs and configs, a string is never split into a "
        f"list, at commas or anywhere else, because a name may contain a "
        f"comma, such as 'depression, with psychosis'."
    )


def _as_list(items: list[str]) -> str:
    """``["x", "y"]``: double quotes read the same in YAML and in Python."""
    return "[" + ", ".join(f'"{item}"' for item in items) + "]"


def _comma_hint(names: tuple[str, ...]) -> str:
    """
    A sentence for one name that holds a comma, which may be two names.

    Empty otherwise. YAML's ``["x, y"]`` is one name, not two.
    """
    if len(names) != 1 or "," not in names[0]:
        return ""
    parts = [p.strip() for p in names[0].split(",") if p.strip()]
    return (
        f" Names are not split at commas; if {names[0]!r} is several "
        f"categories, write each as its own item: {_as_list(parts)}."
    )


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


_BUILD_ERROR_PREFIX = "[build_categories] Error"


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
    otherwise move every weight onto the wrong pair.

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
