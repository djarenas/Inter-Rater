"""Every cleaning decision, declared in one place and versioned with the rating task."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

from ..yaml_utils import refuse_unknown_keys
from ._string_utils import describe_folding, fold, fold_collisions
from .frame_layout import FrameLayout
from .insufficient_data_policy import InsufficientDataPolicy

_ERROR_PREFIX = "[CleanerConfig] Error"
_DEFAULT_MISSING_VALUES: tuple[str, ...] = ("",) # Empty string is safest to assume.
_UNKNOWN_POLICIES = ("error", "empty")
_UNUSED_POLICIES  = ("error", "keep")
_DEFAULT_RARE_THRESHOLD = 10


class CleanerConfig:
    """
    I am every decision a cleaner makes, written down before it runs.

    I can serve as part of the methods section of a paper in machine-readable form. Which strings
    meant nothing, which were repaired and into what, what happened to a
    response nobody declared, how thin the data was allowed to get, etc... All of these
    choices can be stated in one file that is versioned with the analysis, instead of
    later reconstructed from memory or multiple script versions.

    My constructors serve to validate that there is sufficient
    information to build a configuration object for the cleaner. My alternate
    constructor (the class method ``build_from_yaml()``) can take the YAML file
    and perform the checks.

    Since as a configuration object I know nothing about the data, it is left for the cleaner
    to check me against semantics to see if some choices are sensible. For example, whether ``value_map``
    sends a string to a category that actually exists is a question about a rating task.

    Attributes
    ----------
    frame_layout:
        How to read the frame. See ``FrameLayout``. Mainly deals with whether the dataframe
        has headers to check/keep and/or a column with subjectIDs.
    case_sensitive:
        Whether string matching distinguishes case. Governs everything matched:
        category names, ``missing_values``, and ``value_map`` keys alike, so
        there is no way for a value to match one and miss another.
    strip_whitespace:
        Whether to trim before matching. On, so ``" NA "`` catches without
        needing a whitespace variant in every list.
    missing_values:
        Strings that mean no rating. A separate list rather than entries in
        ``value_map`` because absence is the decision most worth seeing at a
        glance. Nulls are always missing regardless of what is listed here --
        an empty spreadsheet cell arrives as a null, not as a string, so it
        could not be listed anyway.
    value_map:
        Repairs: a string as it appears in the file, mapped to the category it
        was meant to be.
    unknown_policy:
        What to do with a value that survives normalisation and is still not a
        category. ``error`` by default, because a response nobody declared is
        usually a sign the data is not what its owner thinks it is.
    unused_categories:
        What to do when a declared category was never chosen. ``error`` by
        default, for the same reason. ``keep`` accepts it: K is a fact about
        what raters could have said, so the category stays in the scheme.
        There is no option to remove it here. A category that should not exist
        is removed from the semantics file, where a reviewer can see it.
        (``drop`` was removed in 2.1.0 for that reason.)
    insufficient_data_drops:
        How thin the data may get. See ``InsufficientDataPolicy``.
    rare_threshold:
        Below this many ratings, the cleaning report marks a used category
        rare: it passes the unused check, but every estimate involving it is
        imprecise. 10 by default. It changes no data and no statistic, only
        what the report flags. At least 1, so the flag cannot be switched off
        by accident.
    """

    # Attributes -------------------------------------------------------------  #

    frame_layout:            FrameLayout
    case_sensitive:          bool
    strip_whitespace:        bool
    missing_values:          tuple[str, ...]
    value_map:               dict[str, str]
    unknown_policy:          str
    unused_categories:       str
    insufficient_data_drops: InsufficientDataPolicy
    rare_threshold:          int

    # Constructor ------------------------------------------------------------  #

    def __init__(
        self,
        frame_layout:            FrameLayout | None = None,
        case_sensitive:          bool = False,
        strip_whitespace:        bool = True,
        missing_values:          Sequence[str] | None = None,
        value_map:               dict[str, str] | None = None,
        unknown_policy:          str = "error",
        unused_categories:       str = "error",
        insufficient_data_drops: InsufficientDataPolicy | None = None,
        rare_threshold:          int = _DEFAULT_RARE_THRESHOLD,
    ) -> None:

        self.frame_layout = frame_layout if frame_layout is not None else FrameLayout()
        self.case_sensitive    = case_sensitive
        self.strip_whitespace  = strip_whitespace
        if isinstance(missing_values, str):
            raise TypeError(_missing_values_is_a_string(missing_values))
        self.missing_values    = tuple(
            _DEFAULT_MISSING_VALUES if missing_values is None
            else missing_values
        )
        self.value_map = dict(value_map) if value_map is not None else {}
        self.unknown_policy    = unknown_policy
        self.unused_categories = unused_categories
        self.insufficient_data_drops = (
            insufficient_data_drops if insufficient_data_drops is not None
            else InsufficientDataPolicy()
        )
        self.rare_threshold = rare_threshold

        self._validate()

    # Validation -------------------------------------------------------------  #

    def _validate(self) -> None:
        self._validate_delegates()
        self._validate_flags()
        self._validate_missing_values()
        self._validate_value_map()
        self._validate_no_double_claim()
        self._validate_policies()
        self._validate_rare_threshold()

    def _validate_delegates(self) -> None:
        if not isinstance(self.frame_layout, FrameLayout):
            raise TypeError(
                f"{_ERROR_PREFIX}: frame_layout must be a FrameLayout, got "
                f"{type(self.frame_layout).__name__}."
            )
        if not isinstance(self.insufficient_data_drops, InsufficientDataPolicy):
            raise TypeError(
                f"{_ERROR_PREFIX}: insufficient_data_drops must be an "
                f"InsufficientDataPolicy, got "
                f"{type(self.insufficient_data_drops).__name__}."
            )

    def _validate_flags(self) -> None:
        for field in ("case_sensitive", "strip_whitespace"):
            if not isinstance(getattr(self, field), bool):
                raise TypeError(
                    f"{_ERROR_PREFIX}: {field} must be a boolean, got "
                    f"{type(getattr(self, field)).__name__}."
                )

    def _validate_missing_values(self) -> None:
        bad = [v for v in self.missing_values if not isinstance(v, str)]
        if bad:
            raise TypeError(
                f"{_ERROR_PREFIX}: missing_values must hold strings, got "
                f"{[type(v).__name__ for v in bad[:3]]}. A null cell is always "
                f"missing and cannot be listed here."
            )

    def _validate_value_map(self) -> None:
        if not isinstance(self.value_map, dict):
            raise TypeError(
                f"{_ERROR_PREFIX}: value_map must be a mapping of file string "
                f"to category name, got {type(self.value_map).__name__}."
            )
        for key, value in self.value_map.items():
            if not isinstance(key, str) or not isinstance(value, str):
                raise TypeError(
                    f"{_ERROR_PREFIX}: value_map must map string to string, but "
                    f"{key!r} -> {value!r} is "
                    f"{type(key).__name__} -> {type(value).__name__}. To mark "
                    f"a string as absent, list it in missing_values instead."
                )
            if not key:
                raise ValueError(
                    f"{_ERROR_PREFIX}: value_map has an empty key. An empty "
                    f"cell is handled by missing_values, not here."
                )

        # Keys that match the same cells must agree on what those cells mean.
        # Otherwise the last one silently wins. Keys that agree ("Y" and "y"
        # both to Include) are a harmless duplicate.
        conflicts = [
            group for group in fold_collisions(
                list(self.value_map),
                case_sensitive   = self.case_sensitive,
                strip_whitespace = self.strip_whitespace,
            )
            if len({self.value_map[k] for k in group}) > 1
        ]
        if conflicts:
            shown = ", ".join(
                " and ".join(f"{k!r} -> {self.value_map[k]!r}" for k in group)
                for group in conflicts[:3]
            )
            raise ValueError(
                f"{_ERROR_PREFIX}: value_map maps keys that match the same "
                f"cells to different categories: {shown}. "
                f"{describe_folding(case_sensitive=self.case_sensitive, strip_whitespace=self.strip_whitespace)} "
                f"Make them agree, or set case_sensitive=True / "
                f"strip_whitespace=False if they are meant to differ."
            )

    def _validate_no_double_claim(self) -> None:
        """
        A string cannot both mean nothing and mean something.

        Folded before comparing, using the same rule the cleaner will apply to
        data, so a config that validates here cannot behave differently there.
        """
        missing = {self._fold(v) for v in self.missing_values}
        claimed = sorted(
            key for key in self.value_map if self._fold(key) in missing
        )
        if claimed:
            raise ValueError(
                f"{_ERROR_PREFIX}: claims {len(claimed)} string(s) twice "
                f"(e.g. {claimed[:3]}): they appear in missing_values and are "
                f"also mapped by value_map. Decide whether each means no "
                f"rating or a category, and list it once."
                + ("" if self.case_sensitive else
                   " Matching is case-insensitive, so entries differing only "
                   "in case collide.")
            )

    def _validate_policies(self) -> None:
        if self.unknown_policy not in _UNKNOWN_POLICIES:
            raise ValueError(
                f"{_ERROR_PREFIX}: unknown_policy must be one of "
                f"{list(_UNKNOWN_POLICIES)}, got {self.unknown_policy!r}. "
                f"'error' stops on a response nobody declared; 'empty' treats "
                f"it as no rating."
            )
        if self.unused_categories == "drop":
            raise ValueError(
                f"{_ERROR_PREFIX}: unused_categories='drop' was removed in "
                f"2.1.0. The cleaner no longer changes the categories you "
                f"declared. Either set unused_categories='keep', or remove the "
                f"category from your semantics file yourself."
            )
        if self.unused_categories not in _UNUSED_POLICIES:
            raise ValueError(
                f"{_ERROR_PREFIX}: unused_categories must be one of "
                f"{list(_UNUSED_POLICIES)}, got "
                f"{self.unused_categories!r}."
            )

    def _validate_rare_threshold(self) -> None:
        # bool is a subclass of int in Python (PEP 285), so True would pass as 1
        if isinstance(self.rare_threshold, bool) or not isinstance(self.rare_threshold, int):
            raise TypeError(
                f"{_ERROR_PREFIX}: rare_threshold must be an integer, got "
                f"{type(self.rare_threshold).__name__}."
            )
        if self.rare_threshold < 1:
            raise ValueError(
                f"{_ERROR_PREFIX}: rare_threshold must be at least 1, got "
                f"{self.rare_threshold}. Below it, a used category is marked "
                f"rare in the cleaning report; 0 would never mark one."
            )

    def _fold(self, value: str) -> str:
        """My matching rule, applied to one string."""
        return fold(
            value,
            case_sensitive   = self.case_sensitive,
            strip_whitespace = self.strip_whitespace,
        )

    # Classmethods -----------------------------------------------------------  #

    @classmethod
    def build_from_dict(cls, spec: dict) -> CleanerConfig:
        """
        Build from a plain mapping, as parsed from YAML. ``frame_layout`` and
        ``insufficient_data_drops`` are nested blocks; unknown keys are refused.
        """
        spec   = dict(spec)
        layout = spec.pop("frame_layout", None)
        drops  = spec.pop("insufficient_data_drops", None)
        # The two nested blocks were popped above; they are valid keys too,
        # so the list a typo is answered with names them.
        refuse_unknown_keys(spec, {
            "case_sensitive", "strip_whitespace", "missing_values",
            "value_map", "unknown_policy", "unused_categories",
            "frame_layout", "insufficient_data_drops", "rare_threshold",
        }, cls.__name__)

        try:
            frame_layout = FrameLayout.build_from_dict(layout) if layout else None
        except (KeyError, TypeError, ValueError) as error:
            raise type(error)(f"{_ERROR_PREFIX}: {error}") from error

        try:
            insufficient = (
                InsufficientDataPolicy.build_from_dict(drops) if drops else None
            )
        except (KeyError, TypeError, ValueError) as error:
            raise type(error)(f"{_ERROR_PREFIX}: {error}") from error

        return cls(
            frame_layout            = frame_layout,
            insufficient_data_drops = insufficient,
            **spec,
        )

    @classmethod
    def build_from_yaml(cls, path: str | Path) -> CleanerConfig:
        """
        Build from a YAML file, for example:

        .. code-block:: yaml

            frame_layout:
              use_column_names: true
              subject_id_col: abstract_id
            case_sensitive: false
            missing_values: ["", "NA", "NOT SHOWN"]
            value_map:
              inc: include
              "1": include
              exc: exclude
              "-1": exclude
            unknown_policy: error
            unused_categories: error
            insufficient_data_drops:
              min_ratings_per_rater: 2
              min_ratings_per_subject: 2
            rare_threshold: 10
        """
        import yaml

        with open(path, "r", encoding="utf-8") as handle:
            spec = yaml.safe_load(handle)
        if not isinstance(spec, dict):
            raise TypeError(
                f"{_ERROR_PREFIX}: {path} must contain a YAML mapping, got "
                f"{type(spec).__name__}."
            )
        return cls.build_from_dict(spec)

    def to_dict(self) -> dict:
        """
        Me in plain types, in the shape ``build_from_dict`` reads.

        So a cleaning report can carry the exact config that produced it, and
        ``CleanerConfig.build_from_dict(config.to_dict()) == config``.
        """
        layout = self.frame_layout
        drops  = self.insufficient_data_drops
        return {
            "frame_layout": {
                "use_column_names": layout.use_column_names,
                "subject_id_col":   layout.subject_id_col,
            },
            "case_sensitive":    self.case_sensitive,
            "strip_whitespace":  self.strip_whitespace,
            "missing_values":    list(self.missing_values),
            "value_map":         dict(self.value_map),
            "unknown_policy":    self.unknown_policy,
            "unused_categories": self.unused_categories,
            "insufficient_data_drops": {
                "min_ratings_per_rater":   drops.min_ratings_per_rater,
                "min_ratings_per_subject": drops.min_ratings_per_subject,
            },
            "rare_threshold":    self.rare_threshold,
        }

    # Comparison and display -------------------------------------------------  #

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, CleanerConfig):
            return NotImplemented
        return all(
            getattr(self, field) == getattr(other, field)
            for field in (
                "frame_layout", "case_sensitive", "strip_whitespace",
                "missing_values", "value_map", "unknown_policy",
                "unused_categories", "insufficient_data_drops",
                "rare_threshold",
            )
        )

    __hash__ = None  # type: ignore[assignment]

    def __repr__(self) -> str:
        drops = self.insufficient_data_drops
        return (
            f"CleanerConfig(\n"
            f"    frame_layout      = {self.frame_layout}\n"
            f"    case_sensitive    = {self.case_sensitive}\n"
            f"    strip_whitespace  = {self.strip_whitespace}\n"
            f"    missing_values    = {list(self.missing_values)}\n"
            f"    value_map         = {len(self.value_map)} repair(s)\n"
            f"    unknown_policy    = {self.unknown_policy!r}\n"
            f"    unused_categories = {self.unused_categories!r}\n"
            f"    insufficient_data_drops = per_rater>={drops.min_ratings_per_rater}, "
            f"per_subject>={drops.min_ratings_per_subject}\n"
            f"    rare_threshold    = {self.rare_threshold}\n"
            f")"
        )


def _missing_values_is_a_string(value: str) -> str:
    """
    The error for ``missing_values`` given as one string, not a list.

    A string is never split into markers: ``"NA"`` would become ``N`` and
    ``A``, and any cell holding either would silently count as missing.
    """
    text = value.strip()
    if text.startswith("[") and text.endswith("]"):
        text = text[1:-1]
    parts = [p.strip() for p in text.split(",") if p.strip()] or [value]
    quoted = (
        " It looks like a list inside quotes: remove the quotes."
        if value.strip().startswith("[") else ""
    )
    # Double quotes: ["NA"] reads the same in YAML and in Python
    suggestion = "[" + ", ".join(f'"{p}"' for p in parts) + "]"
    return (
        f"{_ERROR_PREFIX}: missing_values must be a list, got the string "
        f"{value!r}. Did you mean {suggestion}?{quoted} In interrater's YAMLs "
        f"and configs, a string is never split into a list, at commas or "
        f"anywhere else."
    )
