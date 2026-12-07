"""A messy frame becomes a validated Ratings, with a report of every change."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import numpy as np

from ..contracts import EMPTY, INDEX_DTYPE, LABEL_DTYPE
from ..data_objects.ratings import Ratings
from ..semantics.ratings_semantics import RatingsSemantics
from . import _drop_utils as _d
from . import _string_utils as _s
from ..reports.category_report import CategoryReport
from ..reports.cleaning_report import CleaningReport
from ..reports.drop_report import DropPass, DropReport
from ..reports.matching_report import MatchingReport
from .cleaner_config import CleanerConfig

_ERROR_PREFIX = "[RatingsCleaner] Error"


class RatingsCleaner:
    """
    I turn a messy pandas DataFrame into a Ratings, with a CleaningReport of
    everything I changed.

    I am the preferred way to build a Ratings. The ``Ratings`` constructor is
    strict: it takes an array of codes, gives no report and takes no
    cleaning choices.

    I check the config against the semantics before reading any cell. A
    repair pointing at a category that does not exist, or a missing marker
    that is also a valid response, is a contradiction between the two files,
    and it is reported before any data error.

    Matching happens on text: normalising, missing markers and repairs.
    Once every cell is a category name or nothing, it is encoded as an int8
    position for the Ratings.

    Every change is counted, attributed to the rule that caused it, and
    broken down per rater. Absent cells spread evenly over raters usually
    come from the design; absent cells in one column usually mean a rater
    stopped partway. Only the breakdown tells the two apart.

    Parameters
    ----------
    frame : pd.DataFrame
        The data, as strings. Read the file first, with ``dtype=str``.
    semantics : RatingsSemantics
        Who the raters are and what they could say.
    config : CleanerConfig | None
        The cleaning choices. None takes the strict defaults.

    Attributes
    ----------
    ratings : Ratings
        The cleaned data.
    report : CleaningReport
        Every change made, with the config and the declared and effective
        semantics.
    """

    # Attributes -------------------------------------------------------------  #

    _frame:               pd.DataFrame
    _declared_semantics:  RatingsSemantics
    _effective_semantics: RatingsSemantics
    _config:              CleanerConfig

    ratings: Ratings
    report:  CleaningReport


    # Constructor ------------------------------------------------------------  #

    def __init__(
        self,
        frame:     pd.DataFrame,
        semantics: RatingsSemantics,
        config:    CleanerConfig | None = None,
    ) -> None:
        self._check_constructor_inputs(frame, semantics, config)

        self._frame              = frame
        self._declared_semantics = semantics
        self._config             = config or CleanerConfig()

        self.ratings, self.report = self._clean()

    # Helper methods ---------------------------------------------------------  #

    @staticmethod
    def _check_constructor_inputs(
        frame:     pd.DataFrame,
        semantics: RatingsSemantics,
        config:    CleanerConfig | None,
    ) -> None:
        """
        Check the argument types before anything is stored. The contents are
        checked later.

        A path gets its own message, since passing one instead of a frame is
        the commonest mistake. Repeated column names are refused here:
        ``frame[name]`` then returns two columns, which fails later with an
        unrelated numpy error, and with ``use_column_names`` off nothing else
        would catch it.
        """
        if isinstance(frame, (str, Path)):
            raise TypeError(
                f"{_ERROR_PREFIX}: frame must be a pandas DataFrame, got the "
                f"path {str(frame)!r}. Read the file first, so that how it "
                f"was read (separator, header, nulls) is your choice, e.g. "
                f"pandas.read_csv(path, dtype=str)."
            )

        if not isinstance(frame, pd.DataFrame):
            raise TypeError(
                f"{_ERROR_PREFIX}: frame must be a pandas DataFrame, got "
                f"{type(frame).__name__}."
            )

        duplicated = frame.columns[frame.columns.duplicated()].tolist()
        if duplicated:
            raise ValueError(
                f"{_ERROR_PREFIX}: the frame has {len(duplicated)} repeated "
                f"column name(s) (e.g. {duplicated[:3]}). Selecting one of "
                f"them returns two columns rather than one, which nothing "
                f"downstream can read. Rename them before cleaning."
            )

        if not isinstance(semantics, RatingsSemantics):
            raise TypeError(
                f"{_ERROR_PREFIX}: semantics must be a RatingsSemantics, got "
                f"{type(semantics).__name__}. Build one directly or with "
                f"RatingsSemantics.build_from_yaml."
            )

        if config is not None and not isinstance(config, CleanerConfig):
            raise TypeError(
                f"{_ERROR_PREFIX}: config must be a CleanerConfig or None, "
                f"got {type(config).__name__}. None takes the strict "
                f"defaults; build one directly or with "
                f"CleanerConfig.build_from_yaml."
            )

    def _clean(self) -> tuple[Ratings, CleaningReport]:
        """
        Run the whole pipeline. Returns the Ratings and its report.

        The report is kept beside the Ratings, not inside it: a Ratings holds
        the data as it is, not how it got there.
        """
        self._check_config_against_semantics()

        subject_ids, columns = self._interpret_frame()
        codes, matching      = self._encode(columns)
        codes, subject_ids, raters, drops = self._drop(codes, subject_ids)
        categories = self._check_unused_categories(codes)

        self._effective_semantics = self._effective_semantics_for(
            raters, n_subjects=codes.shape[0],
        )

        # Ratings names itself; the cleaner's prefix adds that the array it
        # refused came out of the cleaning, not straight from the file.
        try:
            ratings = Ratings(codes, self._effective_semantics, subject_ids)
        except (TypeError, ValueError) as error:
            raise type(error)(f"{_ERROR_PREFIX}: {error}") from error

        report = CleaningReport(
            config              = self._config,
            declared_semantics  = self._declared_semantics,
            effective_semantics = self._effective_semantics,
            shape_in            = (len(self._frame), len(self._frame.columns)),
            shape_out           = (ratings.n_subjects, ratings.n_raters),
            matching            = matching,
            drops               = drops,
            categories          = categories,
        )
        return ratings, report

    def _check_config_against_semantics(self) -> None:
        """
        Checks that the choices in the cleaner configuration are 
        consistent with the semantics of the Ratings. For example, 
        value_map may be inconsistent in trying to map strings to a
        category that does not exist in semantics.
        """
        self._check_names_distinct_after_folding()

        names  = self._declared_semantics.categories.names
        folded = {self._fold(n): n for n in names}

        unknown = sorted(
            f"{written!r} -> {meant!r}"
            for written, meant in self._config.value_map.items()
            if meant not in names
        )
        if unknown:
            raise ValueError(
                f"{_ERROR_PREFIX}: the config repairs {len(unknown)} string(s) into "
                f"categories this rating task does not have (e.g. {unknown[:3]}). "
                f"Declared categories are {list(names)}."
            )

        collides = sorted(
            marker for marker in self._config.missing_values
            if self._fold(marker) in folded and marker != ""
        )
        if collides:
            raise ValueError(
                f"{_ERROR_PREFIX}: the config treats {collides[:3]} as meaning no rating, "
                f"but {[folded[self._fold(c)] for c in collides[:3]]} is a "
                f"declared category. A response a rater was offered cannot "
                f"also be a marker for absence."
            )

    def _check_names_distinct_after_folding(self) -> None:
        """
        Refuse category names the matching rule cannot tell apart.

        Matched as one, every answer for either would be coded as the same
        category, the other would look unused, and K would still count both.
        The semantics alone cannot decide this: 'A' and 'a' are distinct
        under case_sensitive=True. So it is checked here, the first point
        where both the names and the matching rule are known, before any
        cell is read.
        """
        collisions = _s.fold_collisions(
            self._declared_semantics.categories.names,
            case_sensitive   = self._config.case_sensitive,
            strip_whitespace = self._config.strip_whitespace,
        )
        if collisions:
            shown = ", ".join(" and ".join(repr(n) for n in g) for g in collisions[:3])
            rule = _s.describe_folding(
                case_sensitive   = self._config.case_sensitive,
                strip_whitespace = self._config.strip_whitespace,
            )
            raise ValueError(
                f"{_ERROR_PREFIX}: the categories {shown} cannot be told apart. "
                f"{rule} The cleaner would code them as one category. Rename "
                f"one, or set case_sensitive=True / strip_whitespace=False if "
                f"the difference is meant."
            )

    def _interpret_frame(self) -> tuple[np.ndarray, list]:
        """
        Work out which column is which, and lift out the subject ids.

        The subject id column, if one was named, is taken out first so the
        rest are rater columns. Whether their labels have to match the
        declared raters is the layout's call; when they do not, names come
        from the semantics by position.

        ``n_subjects`` is checked here, against the frame as handed in. It was
        an expectation about the input, so checking it after dropping would
        turn every legitimate drop into a failure.
        """
        layout  = self._config.frame_layout
        frame   = self._frame
        columns = list(frame.columns)

        subject_ids = None
        if layout.subject_id_col is not None:
            if layout.subject_id_col not in columns:
                raise KeyError(
                    f"{_ERROR_PREFIX}: subject_id_col {layout.subject_id_col!r} is not a "
                    f"column of this frame. Columns are {columns}."
                )
            subject_ids = np.asarray(
                frame[layout.subject_id_col].astype(str), dtype=LABEL_DTYPE
            )
            columns = [c for c in columns if c != layout.subject_id_col]

        declared = self._declared_semantics.n_subjects
        if declared is not None and len(frame) != declared:
            raise ValueError(
                f"{_ERROR_PREFIX}: the frame has {len(frame):,} row(s) but the semantics "
                f"expect {declared:,}. That expectation is about the data "
                f"handed in, not what survives cleaning. Either this is not "
                f"the file the rating task describes, or set n_subjects to None."
            )

        expected = list(self._declared_semantics.raters)
        if layout.use_column_names:
            if columns != expected:
                raise ValueError(
                    f"{_ERROR_PREFIX}: the frame's rater columns are {columns} but the "
                    f"semantics declare {expected}. Columns must match by name "
                    f"and in order. Check the file for an extra or renamed "
                    f"column, or set use_column_names=False to take names by "
                    f"position instead."
                )
        elif len(columns) != len(expected):
            raise ValueError(
                f"{_ERROR_PREFIX}: the frame has {len(columns)} rater column(s) but the "
                f"semantics declare {len(expected)}: {expected}."
            )

        # Ratings are matched as text, and a decimal column has lost how its
        # values were written: '1' became 1.0 and '1.50' became 1.5. pandas
        # does this to a numeric column with a blank cell. Refused outright
        # rather than matched, since a match on such a column is luck.
        decimal = [c for c in columns if frame[c].dtype.kind == "f"]
        if decimal:
            raise TypeError(
                f"{_ERROR_PREFIX}: rater column(s) {decimal} were read as decimal "
                f"numbers ({frame[decimal[0]].dtype}), usually because a numeric "
                f"column has blank cells. Decimals lose how a rating was written "
                f"('1' becomes 1.0, '1.50' becomes 1.5), so they cannot be "
                f"matched to categories. Read the file as text, e.g. "
                f"pd.read_csv(path, dtype=str)."
            )

        return subject_ids, columns

    def _encode(self, columns: list) -> tuple[np.ndarray, MatchingReport]:
        """
        Match every cell and encode it as a category position or EMPTY.

        One lookup does all the matching (categories, missing markers and
        repairs), so a string cannot match one rule under normalisation and
        a different one later. Counting happens per distinct token rather
        than per cell, which is why the report can attribute a cell to the
        rule that caught it instead of only totalling outcomes.

        Anything that matches nothing is an unknown, and what happens then is
        ``unknown_policy``: stop, or record it and treat it as no rating.
        """
        cfg    = self._config
        names  = self._declared_semantics.categories.names
        raters = list(self._declared_semantics.raters)

        lookup, origin = _s.build_lookup(
            names, cfg.missing_values, cfg.value_map, EMPTY,
            case_sensitive   = cfg.case_sensitive,
            strip_whitespace = cfg.strip_whitespace,
        )
        # Folded tokens are what we match on; reports name what was declared.
        from_missing = {self._fold(m): m for m in cfg.missing_values}
        from_repair  = {self._fold(k): k for k in cfg.value_map}

        n_rows = len(self._frame)
        codes  = np.empty((n_rows, len(columns)), dtype=INDEX_DTYPE)

        n_null          = 0
        missing_matched = {m: 0 for m in cfg.missing_values}
        repairs         = {k: 0 for k in cfg.value_map}
        unknown_values: dict[str, int] = {}
        per_rater_null    = {}
        per_rater_missing = {}
        per_rater_unknown = {}

        for position, column in enumerate(columns):
            rater  = raters[position]
            values = self._frame[column]
            null   = values.isna().to_numpy()

            folded = np.array(
                [
                    "" if is_null else self._fold(str(raw))
                    for raw, is_null in zip(values.to_numpy(), null)
                ],
                dtype=object,
            )

            column_codes = np.full(n_rows, EMPTY, dtype=INDEX_DTYPE)
            unknown_here = 0

            for token, count in zip(*np.unique(folded[~null], return_counts=True)):
                where = (folded == token) & ~null
                if token in lookup:
                    column_codes[where] = lookup[token]
                    kind = origin[token]
                    if kind == "missing":
                        missing_matched[from_missing[token]] += int(count)
                    elif kind == "repair":
                        repairs[from_repair[token]] += int(count)
                else:
                    unknown_here += int(count)
                    unknown_values[token] = unknown_values.get(token, 0) + int(count)

            if unknown_here and cfg.unknown_policy == "error":
                examples = sorted(unknown_values, key=lambda t: -unknown_values[t])[:3]
                raise ValueError(
                    f"{_ERROR_PREFIX}: rater {rater!r} gave {unknown_here:,} response(s) "
                    f"that are neither a declared category nor a marker for "
                    f"absence (e.g. {examples}). Declared categories are "
                    f"{list(names)}. Add a value_map entry to repair them, "
                    f"list them in missing_values, or set "
                    f"unknown_policy='empty' to treat them as no rating."
                )

            codes[:, position]        = column_codes
            per_rater_null[rater]     = int(null.sum())
            per_rater_unknown[rater]  = unknown_here
            per_rater_missing[rater]  = int((column_codes == EMPTY).sum())
            n_null                   += int(null.sum())

        report = MatchingReport(
            n_cells         = n_rows * len(columns),
            n_null          = n_null,
            missing_matched = missing_matched,
            repairs         = repairs,
            unknown_values  = unknown_values,
            per_rater_null    = per_rater_null,
            per_rater_missing = per_rater_missing,
            per_rater_unknown = per_rater_unknown,
            subject_missing_distribution = _d.distribution(
                (codes == EMPTY).sum(axis=1)
            ),
        )
        return codes, report

    def _drop(
        self, codes: np.ndarray, subject_ids: np.ndarray | None
    ) -> tuple[np.ndarray, np.ndarray, list[str], DropReport]:
        """
        Remove raters and subjects holding too little data to be worth keeping.

        Sweeps repeat until one drops nothing, since dropping is not
        symmetric and one sweep can leave data below the minimums. Counts are
        taken before the drop so the report can
        say how much each casualty held when it went: the count it was judged
        on, in the pass that removed it, not its count before any dropping.

        Subject ids are generated here if the frame had none, because a row
        must be nameable before it can be reported as dropped.
        """
        policy = self._config.insufficient_data_drops
        raters = list(self._declared_semantics.raters)

        if subject_ids is None:
            subject_ids = np.array(
                [f"subject{i}" for i in range(codes.shape[0])], dtype=LABEL_DTYPE
            )

        (keep_s, keep_r, per_pass,
         subject_held, rater_held) = _d.sweep_until_settled(
            codes, policy.min_ratings_per_rater, policy.min_ratings_per_subject,
        )

        dropped_raters = {
            raters[i]: int(rater_held[i])
            for i in np.flatnonzero(~keep_r)
        }
        dropped_ids = tuple(subject_ids[~keep_s].tolist())

        report = DropReport(
            min_ratings_per_rater   = policy.min_ratings_per_rater,
            min_ratings_per_subject = policy.min_ratings_per_subject,
            passes    = tuple(
                DropPass(number=i + 1, n_raters=r, n_subjects=s) for i, (r, s) in enumerate(per_pass)
            ),
            dropped_raters      = dropped_raters,
            dropped_subject_ids = dropped_ids,
            dropped_subject_distribution = _d.distribution(
                subject_held[~keep_s]
            ),
        )
        return (
            codes[np.ix_(keep_s, keep_r)],
            subject_ids[keep_s],
            [r for r, keep in zip(raters, keep_r) if keep],
            report,
        )

    def _check_unused_categories(self, codes: np.ndarray) -> CategoryReport:
        """
        Count each category's ratings and apply ``unused_categories``.

        Under ``error``, a category nobody chose stops the run. Under
        ``keep``, it stays: K is what raters could have said, not what they
        did say. The declared categories are never changed.
        """
        names  = self._declared_semantics.categories.names
        counts = {
            name: int((codes == index).sum())
            for index, name in enumerate(names)
        }
        unused = tuple(name for name, n in counts.items() if n == 0)
        policy = self._config.unused_categories

        if unused and policy == "error":
            raise ValueError(
                f"{_ERROR_PREFIX}: {len(unused)} declared categor(ies) were never chosen "
                f"by anybody: {list(unused)}. This can be true of the cohort, "
                f"or a sign of a mistake in the file or the semantics. Set "
                f"unused_categories='keep' to accept it, or remove them from "
                f"your semantics file if they should not be in the scheme."
            )

        return CategoryReport(
            counts = counts,
            policy = policy,
            action = "kept",
            unused = unused,
            labels = dict(self._declared_semantics.categories.labels),
            rare_threshold = self._config.rare_threshold,
        )

    def _effective_semantics_for(
        self, raters: list[str], n_subjects: int,
    ) -> RatingsSemantics:
        """
        The semantics the surviving data describes.

        A Ratings must carry semantics that match what it holds, so when a
        rater was dropped, ``ratings.semantics`` differs from the declared
        one; the report shows both. ``n_subjects`` is not carried over: it
        was an expectation about the frame handed in, checked before any row
        was touched. The declared semantics are reused as they are when they
        still fit: same raters and, if ``n_subjects`` is stated, every
        subject kept.
        """
        declared = self._declared_semantics
        if (
            list(raters) == list(declared.raters)
            and (declared.n_subjects is None or declared.n_subjects == n_subjects)
        ):
            return self._declared_semantics

        try:
            return RatingsSemantics(
                raters          = raters,
                categories      = declared.categories,
                n_subjects      = None,
                unique_subjects = self._declared_semantics.unique_subjects,
            )
        except (TypeError, ValueError) as error:
            raise type(error)(
                f"{_ERROR_PREFIX}: what survived cleaning is not a rating "
                f"task that can exist: {error}"
            ) from error

    def _fold(self, value: str) -> str:
        return _s.fold(
            value,
            case_sensitive   = self._config.case_sensitive,
            strip_whitespace = self._config.strip_whitespace,
        )