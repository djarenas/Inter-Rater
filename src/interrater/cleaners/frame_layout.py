"""How to read the frame, as opposed to what the rating task means."""

from __future__ import annotations

from ..yaml_utils import refuse_unknown_keys

_ERROR_PREFIX = "[FrameLayout] Error"

class FrameLayout:
    """
    I describe the file, not the rating task.

    The rest of the cleaner's config (which strings mean nothing, what to do
    with an undeclared response, how thin the data may get) is about the
    research and carries over to a second export of the same rating task. I
    am the part that may not: which column holds the subject ids, and whether
    the column labels can be trusted.

    Whether the file had a header is decided when it is read, before the
    cleaner sees the frame; pandas gives integer labels when it had none. I
    decide only whether to trust the labels the frame has.

    Attributes
    ----------
    use_column_names : bool
        True: the frame's rater column labels must equal the declared raters,
        in order, or the cleaner refuses the frame. False: the labels are
        ignored and rater names come from the semantics by position.
    subject_id_col : str | None
        Which column holds subject ids, or None to generate them by position.
        Independent of ``use_column_names``: a file whose rater columns are
        R1 and R2 while the raters are ann and bob can ignore the labels and
        still keep its id column. The cleaner checks that the column exists.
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
        """Build from the ``frame_layout`` block of a cleaner config."""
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