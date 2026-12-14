"""How to read the frame, as opposed to what the rating task means."""

from __future__ import annotations

from ..yaml_utils import refuse_unknown_keys

_ERROR_PREFIX = "[FrameLayout] Error"


class FrameLayout:
    """
    I describe the file, not the rating task.

    Everything else a cleaner is configured with (which strings mean nothing,
    what to do with an undeclared response, how thin the data may get) is a
    decision about the research and travels unchanged to another export of the
    same rating task. I am the part that does not travel and is dependent on the
    specific dataframe format: which column holds the subject ids, whether the
    header row can be trusted. A different spreadsheet of the same rating task needs
    a different me.

    The cleaner takes a frame, never a path. Reading the file is the caller's job, and by
    the time a frame reaches a cleaner the question of whether the file had a
    header has already been answered -- pandas assigns integer labels when it
    did not, so nothing downstream could tell the difference anyway. What I
    decide is narrower: whether to trust the labels that are there.

    Attributes
    ----------
    use_column_names:
        True means the frame's column labels must equal the declared raters, in
        order, and anything else is an error. A column nobody declared is a
        mistake and should not become an invented rater. False ignores the labels
        entirely and takes rater names from the semantics by position.
    subject_id_col:
        Which column holds subject ids, or None to generate them positionally.

        Independent of ``use_column_names``. That flag governs whether the
        *rater* labels have to match the declared raters; this one names a
        single column to lift out. A frame always has column labels, so a
        subject id column is findable either way -- and a file whose rater
        columns are called R1, R2 while the raters are ann and bob is exactly
        the case where you want the labels ignored and the id column kept.

        The only requirement is that the column exists, which the cleaner
        checks when it has the frame in front of it.
    """

    # Attributes -------------------------------------------------------------  #

    use_column_names: bool
    subject_id_col:   str | None

    # Constructor ------------------------------------------------------------  #

    def __init__(
        self,
        use_column_names: bool = True,
        subject_id_col:   str | None = None,
    ) -> None:
        self.use_column_names = use_column_names
        self.subject_id_col   = subject_id_col
        self._validate()

    def _validate(self) -> None:
        if not isinstance(self.use_column_names, bool):
            raise TypeError(
                f"{_ERROR_PREFIX}: use_column_names must be a boolean, got "
                f"{type(self.use_column_names).__name__}."
            )

        if self.subject_id_col is None:
            return

        if not isinstance(self.subject_id_col, str):
            raise TypeError(
                f"{_ERROR_PREFIX}: subject_id_col must be a column name or None, got "
                f"{type(self.subject_id_col).__name__}."
            )

    # Classmethods -----------------------------------------------------------  #

    @classmethod
    def build_from_dict(cls, spec: dict) -> FrameLayout:
        """Build from the ``frame_layout`` block of a cleaner config; unknown keys are refused."""
        refuse_unknown_keys(spec, {"use_column_names", "subject_id_col"}, cls.__name__)
        return cls(**spec)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, FrameLayout):
            return NotImplemented
        return (
            self.use_column_names == other.use_column_names
            and self.subject_id_col == other.subject_id_col
        )

    __hash__ = None  # type: ignore[assignment]

    def __repr__(self) -> str:
        return (
            f"FrameLayout(use_column_names={self.use_column_names}, "
            f"subject_id_col={self.subject_id_col!r})"
        )