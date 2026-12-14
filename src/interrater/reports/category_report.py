"""Which declared categories were actually used."""

from __future__ import annotations

from dataclasses import dataclass

from ._wording import counted


@dataclass(frozen=True, kw_only=True)
class CategoryReport:
    """
    I count how many ratings each declared category received. I am part of
    a CleaningReport, and could be part of any other report or result that
    needs these counts.

    A category nobody chose is not automatically a mistake. If a grading
    scheme offers five grades and no student earned a D, that is a fact
    about the class. But an unused category is also what a mistake looks
    like, such as a semantics file listing a category the raters never had.

    Keeping an unused category is the safe answer, because K is a fact about
    what raters could have said. Dropping one changes any coefficient whose
    chance term counts categories (Gwet's AC1 and Brennan-Prediger both),
    while leaving kappa untouched. The damage would be quiet and easy to miss.

    I also record the rare categories, which the unused check does not catch
    and which are more dangerous than the empty ones. A category chosen once in
    three hundred cells passes any test for being used, but estimates
    involving it are imprecise, and a report should say so.

    The counts are of the cleaned data: what survived matching and dropping,
    which is what every coefficient is computed on.

    Attributes
    ----------
    counts : dict[str, int]
        Category name to how many ratings it received.
    policy : str
        What ``unused_categories`` was set to.
    action : str
        What that policy did. Under ``error`` there is no report to read, and
        the cleaner never removes a category, so this is always 'kept'. Kept
        as a field so that report summaries keep the same keys.
    rare_threshold : int
        Below this many ratings a category is called rare.
    unused : tuple[str, ...]
        Categories with no ratings at all.
    labels : dict[str, str]
        Category name to its declared label, shown beside the name when it
        says something the name does not.

    Properties
    ----------
    rare : dict[str, int]
        Categories used, but fewer than rare_threshold times.
    """

    # Attribute declarations
    # Populated at this level
    counts:         dict[str, int]
    policy:         str
    action:         str
    rare_threshold: int
    unused:         tuple[str, ...]
    labels:         dict[str, str]

    @property
    def rare(self) -> dict[str, int]:
        """Used, but so seldom that estimates involving them are imprecise."""
        return {
            name: n
            for name, n in self.counts.items()
            if 0 < n < self.rare_threshold
        }

    def summary(self) -> dict:
        """My record in plain types, for writing to disk."""
        return {
            "counts":         dict(self.counts),
            "unused":         list(self.unused),
            "rare":           dict(self.rare),
            "rare_threshold": self.rare_threshold,
            "policy":         self.policy,
            "action":         self.action,
        }

    def render(self, verbosity: str = "summary") -> str:
        """
        Me as text: 'summary' gives one line of shares, 'full' a row per
        category.
        """
        pad   = "    "
        total = sum(self.counts.values()) or 1
        rare  = self.rare

        # Rare and unused are marked on the category's own row, so nothing
        # else in this section sits where a category name would.
        def mark(name: str) -> str:
            if name in rare:
                return " (rare)"
            if name in self.unused:
                return f" (unused, {self.action})"
            return ""

        def named(name: str) -> str:
            label = self.labels.get(name, "")
            # A label only differing in case says nothing the name does not.
            if label and label.casefold() != name.casefold():
                return f"{name} ({label})"
            return name

        n_ratings = sum(self.counts.values())
        lines = [f"Categories (cleaned data: {counted(n_ratings, 'rating')})"]
        if verbosity == "full":
            width = max([14] + [len(named(n)) + 1 for n in self.counts])
            for name, n in self.counts.items():
                lines.append(
                    f"{pad}{named(name):<{width}} {n:>8,}  ({n / total:.1%}){mark(name)}"
                )
        else:
            shown = ", ".join(
                f"{name} {n / total:.0%}{mark(name)}"
                for name, n in self.counts.items()
            )
            lines.append(f"{pad}share      : {shown}")

        if rare:
            lines += [
                "",
                f"{pad}(rare = fewer than {self.rare_threshold} ratings; "
                f"estimates involving it are imprecise)",
            ]
        return "\n".join(lines)

    def __repr__(self) -> str:
        """My summary rendering."""
        return self.render()
