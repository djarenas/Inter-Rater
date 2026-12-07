"""What a ratings array means, declared before the data is seen."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

from ..contracts import MIN_RATERS, MIN_SUBJECTS
from ..yaml_utils import refuse_unknown_keys
from .categories import Categories, build_categories

_ERROR_PREFIX = "[RatingsSemantics] Error"


class RatingsSemantics:
    """
    I say what a ratings array means: who the raters are, what they could
    answer, and what the data should look like. I hold no ratings and do no
    counting.

    I am usually built from a YAML file, which is versioned with the
    analysis and records what the rating task was.

    I am written before the data is read. If a spreadsheet has five rater
    columns when four raters were declared, the fifth is reported as an
    error.

    I hold nothing from a particular dataset, so I can be reused for another
    dataset from the same rating task. ``n_subjects`` is an expectation that
    gets checked, never filled in.

    Attributes
    ----------
    raters : tuple[str, ...]
        Column labels, in column order, never sorted. Given a count, I
        generate ``rater0, rater1, ...``, numbered from zero to match column
        positions. ``rater0`` is the first rater column of this file, not a
        particular person.
    categories : Categories
        What the integers in the array mean, and how far apart they are. See
        ``Categories``.
    n_subjects : int | None
        How many rows the data should have, or None for no expectation. Stated,
        it is checked; absent, nothing is checked.
    unique_subjects : bool
        Whether repeated subject ids are an error. True by default, because a
        repeated id is often an export bug. Set False for a rating task that
        deliberately re-shows subjects to measure intra-rater consistency.
        Bootstrap draws repeat subjects too; they are not checked against
        this.

    Examples
    --------
    >>> from interrater.semantics import UnorderedCategories
    >>> sem = RatingsSemantics(
    ...     raters     = ["ann", "bob", "cara", "dev"],
    ...     categories = UnorderedCategories(("include", "unsure", "exclude")),
    ... )
    >>> sem.n_raters
    4
    >>> RatingsSemantics(raters=3, categories=sem.categories).raters
    ('rater0', 'rater1', 'rater2')
    """

    # Attributes -------------------------------------------------------------  #

    raters:          tuple[str, ...]
    # Always a tuple, even when a count was passed: __init__ generates the
    # names immediately, so nothing downstream ever sees an int.
    categories:      Categories
    n_subjects:      int | None
    unique_subjects: bool

    # Constructor ------------------------------------------------------------  #

    def __init__(
        self,
        raters:          Sequence[str] | int,
        categories:      Categories,
        n_subjects:      int | None = None,
        unique_subjects: bool = True,
    ) -> None:
        self._check_constructor_inputs(raters, categories, n_subjects, unique_subjects)

        self.raters          = self._as_rater_names(raters)
        self.categories      = categories
        self.n_subjects      = n_subjects
        self.unique_subjects = unique_subjects
        self._validate()

    # Class methods ----------------------------------------------------------  #

    @classmethod
    def build_from_dict(
        cls, spec: dict, base_dir: str | Path | None = None
    ) -> RatingsSemantics:
        """
        Build from a plain mapping, as parsed from YAML.

        ``raters`` is either a list of names or an integer count.
        ``categories`` is a mapping dispatched by ``kind``; see
        ``build_categories``. ``base_dir`` is where a relative
        ``categories.weights_file`` is read from; ``build_from_yaml`` sets it
        to the folder of the semantics file.
        """
        # Without this, a misspelt optional key would be ignored and its
        # check would not run.
        refuse_unknown_keys(
            spec, {"raters", "categories", "n_subjects", "unique_subjects"},
            cls.__name__,
        )

        missing = {"raters", "categories"} - set(spec)
        if missing:
            raise KeyError(
                f"{_ERROR_PREFIX}: config is missing {sorted(missing)}. A "
                f"rating task must declare who rated and what they could say."
            )

        # build_categories names itself but not the config it was reached
        # through, and somebody debugging a YAML file needs to know which
        # block was wrong.
        try:
            categories = build_categories(spec["categories"], base_dir=base_dir)
        except (KeyError, TypeError, ValueError, FileNotFoundError) as error:
            raise type(error)(f"{_ERROR_PREFIX}: {error}") from error

        return cls(
            raters          = spec["raters"],
            categories      = categories,
            n_subjects      = spec.get("n_subjects"),
            unique_subjects = spec.get("unique_subjects", True),
        )

    @classmethod
    def build_from_yaml(cls, path: str | Path) -> RatingsSemantics:
        """
        Build from a YAML file.

        The file is the rating task declaration, versioned alongside the analysis:

        .. code-block:: yaml

            raters: [ann, bob, cara, dev]
            categories:
              kind: ordered
              names: [mild, moderate, severe]
              weighting: quadratic
            n_subjects: 1617
            unique_subjects: true
        """
        import yaml

        with open(path, "r", encoding="utf-8") as handle:
            spec = yaml.safe_load(handle)
        if not isinstance(spec, dict):
            raise TypeError(
                f"{_ERROR_PREFIX}: {path} must contain a YAML mapping, got "
                f"{type(spec).__name__}."
            )
        return cls.build_from_dict(spec, base_dir=Path(path).parent)

    # Public API -------------------------------------------------------------  #

    @property
    def n_raters(self) -> int:
        """How many raters are declared: one per column."""
        return len(self.raters)

    @property
    def n_categories(self) -> int:
        """K, owned by the categories. Never inferred from any array."""
        return self.categories.n_categories

    def to_dict(self) -> dict:
        """
        The mapping ``build_from_dict`` rebuilds this semantics from.

        The inverse of construction, so a corrected declaration can be written
        out. Every field is written, including ``n_subjects: null``, so the
        file shows everything that can be set.

        Generated rater names are emitted as names. Somebody who declared a
        count of three gets ``[rater0, rater1, rater2]`` back.
        """
        return {
            "raters":          list(self.raters),
            "categories":      self.categories.to_dict(),
            "n_subjects":      self.n_subjects,
            "unique_subjects": self.unique_subjects,
        }

    def index_of_rater(self, rater: str) -> int:
        """Which column holds ``rater``."""
        try:
            return self.raters.index(rater)
        except ValueError:
            raise KeyError(
                f"{_ERROR_PREFIX}: no rater {rater!r}. Known: "
                f"{list(self.raters)}."
            ) from None

    # Comparison and display -------------------------------------------------  #

    def __eq__(self, other: object) -> bool:
        """
        Equal when both declare the same rating task.

        Returns NotImplemented for anything that is not a RatingsSemantics,
        so Python answers False instead of raising.
        """
        if not isinstance(other, RatingsSemantics):
            return NotImplemented
        return (
            self.raters == other.raters
            and self.categories == other.categories
            and self.n_subjects == other.n_subjects
            and self.unique_subjects == other.unique_subjects
        )

    __hash__ = None  # type: ignore[assignment]

    def __repr__(self) -> str:
        expected = "any" if self.n_subjects is None else f"{self.n_subjects:,}"
        return (
            f"RatingsSemantics(\n"
            f"    raters          = {list(self.raters)}\n"
            f"    categories      = {type(self.categories).__name__}"
            f"{list(self.categories.names)}\n"
            f"    n_subjects      = {expected}\n"
            f"    unique_subjects = {self.unique_subjects}\n"
            f")"
        )

    # Helper methods ---------------------------------------------------------  #

    @staticmethod
    def _check_constructor_inputs(
        raters:          Sequence[str] | int,
        categories:      Categories,
        n_subjects:      int | None,
        unique_subjects: bool,
    ) -> None:
        """
        Checks argument types before ``_validate`` checks values, so a wrong
        type gets a clear error.

        A ``str`` is a ``Sequence``, so ``raters="ann"`` would become raters
        'a', 'n', 'n'; it is refused by name. A ``bool`` is an ``int``, so
        bools are refused in both integer fields.
        """
        if isinstance(raters, str):
            raise TypeError(
                f"{_ERROR_PREFIX}: raters must be a sequence of names or a "
                f"count, got the string {raters!r}. A string is a sequence of "
                f"characters, so this would have become "
                f"{len(raters)} rater(s) named "
                f"{[c for c in raters[:3]]}. If you meant "
                f"one name, it would not be an agreement task."
            )

        if isinstance(raters, bool) or not isinstance(raters, (int, Sequence)):
            raise TypeError(
                f"{_ERROR_PREFIX}: raters must be a sequence of names or an "
                f"integer count, got {type(raters).__name__}."
            )

        if not isinstance(raters, int):
            bad = [r for r in raters if not isinstance(r, str)]
            if bad:
                raise TypeError(
                    f"{_ERROR_PREFIX}: raters must hold strings, got "
                    f"{[type(r).__name__ for r in bad[:3]]} "
                    f"(e.g. {bad[:3]}). Rater names label columns; a number "
                    f"here is usually a header row that was read as data."
                )

        if not isinstance(categories, Categories):
            raise TypeError(
                f"{_ERROR_PREFIX}: categories must be a Categories, got "
                f"{type(categories).__name__}. Use UnorderedCategories for a "
                f"nominal scheme, OrderedCategories for a ranked one, or "
                f"WeightedCategories to supply distances directly."
            )

        if n_subjects is not None and (
            isinstance(n_subjects, bool) or not isinstance(n_subjects, int)
        ):
            raise TypeError(
                f"{_ERROR_PREFIX}: n_subjects must be an integer or None, got "
                f"{type(n_subjects).__name__}. None means no expectation."
            )

        if not isinstance(unique_subjects, bool):
            raise TypeError(
                f"{_ERROR_PREFIX}: unique_subjects must be a boolean, got "
                f"{type(unique_subjects).__name__}."
            )

    @staticmethod
    def _as_rater_names(raters: Sequence[str] | int) -> tuple[str, ...]:
        """A count becomes generated names; names are taken as given."""
        if isinstance(raters, int):
            if raters < MIN_RATERS:
                raise ValueError(
                    f"{_ERROR_PREFIX}: needs at least {MIN_RATERS} raters, "
                    f"got {raters}. Agreement is undefined for a single rater."
                )
            return tuple(f"rater{i}" for i in range(raters))
        return tuple(str(name) for name in raters)

    def _validate(self) -> None:
        """
        Checks the values, after ``_check_constructor_inputs`` checked the
        types.
        """
        if len(self.raters) < MIN_RATERS:
            raise ValueError(
                f"{_ERROR_PREFIX}: needs at least {MIN_RATERS} raters, got "
                f"{len(self.raters)}. Agreement is undefined for a single "
                f"rater."
            )

        seen: set[str] = set()
        dupes = [r for r in self.raters if r in seen or seen.add(r)]
        if dupes:
            raise ValueError(
                f"{_ERROR_PREFIX}: raters contains {len(dupes)} duplicate "
                f"name(s) "
                f"(e.g. {dupes[:3]}). Two columns naming the same rater would "
                f"be counted as independent by every coefficient."
            )

        blank = [i for i, r in enumerate(self.raters) if not r.strip()]
        if blank:
            raise ValueError(
                f"{_ERROR_PREFIX}: raters has {len(blank)} blank name(s) at "
                f"position(s) "
                f"{blank[:3]}. Give every column a name, or pass a count to "
                f"generate rater0, rater1, ..."
            )

        if self.n_subjects is not None and self.n_subjects < MIN_SUBJECTS:
            raise ValueError(
                f"{_ERROR_PREFIX}: n_subjects must be at least {MIN_SUBJECTS} "
                f"if "
                f"stated, got {self.n_subjects}. Pass None for no expectation."
            )

