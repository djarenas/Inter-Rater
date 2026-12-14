"""What a cleaner did, in a form you can read or file away."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from ..semantics.ratings_semantics import RatingsSemantics
from ._wording import counted
from .category_report import CategoryReport
from .drop_report import DropReport
from .matching_report import MatchingReport

if TYPE_CHECKING:  # pragma: no cover
    # Annotation only. A cleaner imports its reports, so importing the config
    # back at runtime would close a cycle between the two packages; and a
    # report is meant to be readable without the machinery that made it.
    from ..cleaners.cleaner_config import CleanerConfig

_ERROR_PREFIX = "[CleaningReport] Error"

_VERBOSITIES = ("summary", "full")


@dataclass(frozen=True, kw_only=True)
class CleaningReport:
    """
    I am the receipt for the cleaning step. A Ratings or result object does
    not carry the cleaning steps; the soup does not remember the carrots, I
    do.

    A ``Ratings`` describes its own contents and nothing about where they came
    from, which is what keeps it comparable to any other ratings with the same
    values. Everything that was normalized, repaired, treated as absent or
    dropped along the way lives in me instead, beside the config that decided
    it. With me and the cleaner config, the details for a methods section
    can be archived, rather than read from a script or reconstructed.

    I always hold everything. Verbosity changes how much is printed, never
    what I computed. Two runs of the same data must produce the same record,
    or a reader cannot tell whether a section is missing because nothing
    happened or because somebody turned it off.

    I hold two declarations: declared_semantics, the rating task as written,
    and effective_semantics, the task the cleaned data describes. If the
    cleaner drops a rater for having too few ratings, the original
    declaration no longer describes the data, so the Ratings carries the
    effective one. I keep both, so the change is on record.

    I am frozen. I describe a run that already finished.

    Attributes
    ----------
    config : CleanerConfig
        The rules that were applied. Without it my numbers say what happened
        but not why, and the two together are the whole account.
    declared_semantics : RatingsSemantics
        The rating task as written, before any row was read.
    effective_semantics : RatingsSemantics
        The rating task the surviving data actually describes. Identical to the
        declared one unless a rater was dropped.
    shape_in : tuple[int, int]
        Rows and columns of the frame handed to the cleaner.
    shape_out : tuple[int, int]
        Subjects and raters of the Ratings that came out.
    matching, drops, categories : MatchingReport, DropReport, CategoryReport
        The three stages.

    Properties
    ----------
    n_subjects_lost : int
        Subjects in the frame that are not in the Ratings.
    n_raters_lost : int
        Raters the drop loop removed.
    survived : float
        Fraction of input rows that made it into the Ratings.
    semantics_changed : bool
        Whether the surviving data describes a different rating task.
    k_changed : bool
        Whether the number of categories moved.
    """

    # Attribute declarations
    # Populated at this level

    config:              "CleanerConfig"
    declared_semantics:  RatingsSemantics
    effective_semantics: RatingsSemantics
    shape_in:            tuple[int, int]
    shape_out:           tuple[int, int]
    matching:            MatchingReport
    drops:               DropReport
    categories:          CategoryReport

    # Public API ---------------------------------------------------------  #

    @property
    def n_subjects_lost(self) -> int:
        """Subjects in the frame that are not in the Ratings."""
        return self.shape_in[0] - self.shape_out[0]

    @property
    def n_raters_lost(self) -> int:
        """Raters the drop loop removed."""
        return self.drops.n_raters_dropped

    @property
    def survived(self) -> float:
        """Fraction of input rows that made it into the Ratings."""
        return self.shape_out[0] / self.shape_in[0] if self.shape_in[0] else 0.0

    @property
    def semantics_changed(self) -> bool:
        """
        Whether the surviving data describes a different rating task.

        True when the raters or the categories differ. The cleaner never drops
        a category, so in practice a rater was dropped. Subjects never count:
        they are not declared, so removing them narrows the data without
        narrowing the task. That includes ``n_subjects``, an expectation about
        the frame that the cleaner clears once subjects are dropped.
        """
        declared, effective = self.declared_semantics, self.effective_semantics
        return (
            list(declared.raters) != list(effective.raters)
            or declared.categories != effective.categories
        )

    @property
    def k_changed(self) -> bool:
        """
        Whether the number of categories moved.

        Worth its own question, because it is the change with consequences for
        the arithmetic rather than only for the bookkeeping. The cleaner never
        removes a category, so in a cleaner's report this is always False.
        """
        return (
            self.declared_semantics.n_categories
            != self.effective_semantics.n_categories
        )

    def summary(self) -> dict:
        """
        Everything I hold, in plain types.

        Complete at every verbosity: this is the machine-readable record, and
        it would be useless if a display setting could change it. It carries
        the cleaner config that produced it and the package version, so the
        record alone says how the data was cleaned and by which release.

        ``effective_semantics`` comes out in the same shape a semantics YAML
        takes, so somebody who accepts the change can lift it straight into
        their declaration rather than editing by hand.
        """
        try:
            from .. import __version__ as version
        except ImportError:
            version = "unknown"
        return {
            "_package_version": version,
            "cleaner_config":   self.config.to_dict(),
            "shape_in":  list(self.shape_in),
            "shape_out": list(self.shape_out),
            "n_subjects_lost": self.n_subjects_lost,
            "n_raters_lost":   self.n_raters_lost,
            "survived":        round(self.survived, 6),
            "semantics_changed":   self.semantics_changed,
            "declared_semantics":  self.declared_semantics.to_dict(),
            "effective_semantics": self.effective_semantics.to_dict(),
            "matching":   self.matching.summary(),
            "drops":      self.drops.summary(),
            "categories": self.categories.summary(),
        }

    def to_yaml(self, path: str | Path) -> None:
        """Write my summary beside the config that produced it."""
        import yaml

        with open(path, "w", encoding="utf-8") as handle:
            yaml.safe_dump(self.summary(), handle, sort_keys=False)

    # Helper methods -----------------------------------------------------  #

    def _render_semantics(self) -> list[str]:
        """
        The declaration the data ended up describing, when it is not the one
        that was written.

        Silent when nothing changed, on the same rule as every other section:
        somebody whose declaration survived intact is not asking about it.

        The reasons live in the Drops section (which rater, and why), so this
        reads across into it rather than storing a second copy that could
        disagree.
        """
        if not self.semantics_changed:
            return []

        pad      = "    "
        declared = self.declared_semantics
        effective = self.effective_semantics
        lines = [
            "Semantics",
            f"{pad}declared   : {counted(declared.n_raters, 'rater')} "
            f"{list(declared.raters)}, K={declared.n_categories}",
            f"{pad}effective  : {counted(effective.n_raters, 'rater')} "
            f"{list(effective.raters)}, K={effective.n_categories}",
        ]

        if self.drops.dropped_raters:
            shown = ", ".join(
                f"{name} ({counted(n, 'rating')})"
                for name, n in self.drops.dropped_raters.items()
            )
            lines.append(
                f"{pad}raters     : {shown} fell below "
                f"min_ratings_per_rater and "
                f"{'was' if len(self.drops.dropped_raters) == 1 else 'were'} dropped"
            )

        lines += [
            "",
            f"{pad}Your Ratings carries the effective declaration, not the one "
            f"you wrote.",
            f"{pad}The effective declaration is in summary() in the shape a "
            f"semantics",
            f"{pad}YAML takes, if you want to adopt it.",
        ]
        return lines

    # Display ------------------------------------------------------------  #

    def render(self, verbosity: str = "summary") -> str:
        """
        Me as text, each section at the verbosity given ('summary' or
        'full').
        """
        if verbosity not in _VERBOSITIES:
            raise ValueError(
                f"{_ERROR_PREFIX}: verbosity must be one of "
                f"{list(_VERBOSITIES)}, got "
                f"{verbosity!r}."
            )
        rows_in, cols_in   = self.shape_in
        rows_out, cols_out = self.shape_out
        head = [
            "CleaningReport",
            f"    in         : {counted(rows_in, 'row')} x {counted(cols_in, 'column')}",
            f"    out        : {counted(rows_out, 'subject')} x {counted(cols_out, 'rater')} "
            f"({self.survived:.1%} of rows kept)",
            "",
        ]
        body = [
            self.matching.render(verbosity),
            "",
            self.drops.render(verbosity),
            "",
            self.categories.render(verbosity),
        ]
        semantics = self._render_semantics()
        if semantics:
            body += [""] + semantics
        return "\n".join(head + body)

    def __repr__(self) -> str:
        """My summary rendering."""
        return self.render()
