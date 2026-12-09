"""How thin the data may get before rows and columns are dropped."""

from __future__ import annotations

from ..contracts import MIN_RATINGS_PER_RATER, MIN_RATINGS_PER_SUBJECT
from ..yaml_utils import refuse_unknown_keys

_ERROR_PREFIX = "[InsufficientDataPolicy] Error"


class InsufficientDataPolicy:
    """
    I hold the decisions on how much data is too little, and what to do about it.

    There is extra detail to handle the fact that dropping is not symmetric.
    Removing a rater can push a subject below its threshold, and removing a
    subject can push a rater below its own; therefore, one sweep is not
    enough. Sweeps repeat until one drops nothing.

    What is left is the largest data meeting both minimums, and it is the
    same whichever axis is swept first, so the order is not a choice. Since
    the cascade may remove many raters and/or subjects, the cleaning report
    shows each pass, so the removal reads as a sequence rather than a single
    surprising total.

    My minimums may be raised but never lowered: the floors in ``contracts``
    are what makes a row or column able to participate at all.

    Attributes
    ----------
    min_ratings_per_rater:
        How many subjects a rater must have rated to be kept.
    min_ratings_per_subject:
        How many raters must have rated a subject for it to be kept.
    """

    # Attributes -------------------------------------------------------------  #

    min_ratings_per_rater:   int
    min_ratings_per_subject: int

    # Constructor ------------------------------------------------------------  #

    def __init__(
        self,
        min_ratings_per_rater:   int = MIN_RATINGS_PER_RATER,
        min_ratings_per_subject: int = MIN_RATINGS_PER_SUBJECT,
        method:                  object = None,
    ) -> None:
        # Removed in 2.1.0; kept as a name so it gets this error, not
        # "unexpected keyword".
        if method is not None:
            raise TypeError(
                f"{_ERROR_PREFIX}: method was removed in 2.1.0 (got "
                f"{method!r}). Dropping always repeats until nothing more falls "
                f"below the minimums: the largest data meeting both, whatever "
                f"the order. Delete the method line."
            )
        self.min_ratings_per_rater   = min_ratings_per_rater
        self.min_ratings_per_subject = min_ratings_per_subject
        self._validate()

    def _validate(self) -> None:
        for field, value, floor in (
            ("min_ratings_per_rater", self.min_ratings_per_rater,
             MIN_RATINGS_PER_RATER),
            ("min_ratings_per_subject", self.min_ratings_per_subject,
             MIN_RATINGS_PER_SUBJECT),
        ):
            if not isinstance(value, int) or isinstance(value, bool):
                raise TypeError(
                    f"{_ERROR_PREFIX}: {field} must be an integer, got "
                    f"{type(value).__name__}."
                )
            if value < floor:
                raise ValueError(
                    f"{_ERROR_PREFIX}: {field} is {value}, below the floor of {floor}. "
                    f"That floor is what makes a rater or subject able to take "
                    f"part in any comparison at all; it can be raised as a "
                    f"deliberate choice but not lowered."
                )

    # Class methods ----------------------------------------------------------  #

    @classmethod
    def build_from_dict(cls, spec: dict) -> InsufficientDataPolicy:
        """
        Build from the ``insufficient_data_drops`` block of a cleaner config;
        unknown keys are refused.
        """
        # method is passed on so it gets the removed-in-2.1.0 error.
        refuse_unknown_keys(
            {key: value for key, value in spec.items() if key != "method"},
            {"min_ratings_per_rater", "min_ratings_per_subject"},
            cls.__name__,
        )
        return cls(**spec)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, InsufficientDataPolicy):
            return NotImplemented
        return (
            self.min_ratings_per_rater == other.min_ratings_per_rater
            and self.min_ratings_per_subject == other.min_ratings_per_subject
        )

    __hash__ = None  # type: ignore[assignment]

    def __repr__(self) -> str:
        return (
            f"InsufficientDataPolicy(per_rater="
            f"{self.min_ratings_per_rater}, per_subject="
            f"{self.min_ratings_per_subject})"
        )
