"""
String work for the cleaner.

Free functions over plain strings. Nothing here knows what a rating task is
or holds state.
"""

from __future__ import annotations

import unicodedata
from collections.abc import Sequence


def fold(value: str, *, case_sensitive: bool, strip_whitespace: bool) -> str:
    """
    Normalise a string the way it will be matched.

    Under the defaults ``" NA "`` becomes ``"na"``, so a whitespace variant
    need not appear in every list and a value cannot match a category
    case-insensitively while missing the missing-values list.

    Named for ``str.casefold``, which is the comparison-grade lowercase: it
    handles cases ``lower()`` does not, such as German ``ß`` folding to ``ss``.
    """
    if strip_whitespace:
        value = value.strip()
    return value if case_sensitive else value.casefold()


def fold_collisions(
    values: Sequence[str], *, case_sensitive: bool, strip_whitespace: bool
) -> list[tuple[str, ...]]:
    """
    The groups of different strings that ``fold`` makes the same.

    ``["A", "a", "B"]`` gives ``[("A", "a")]`` under case-insensitive
    matching and ``[]`` under case-sensitive. Repeats of the very same string
    are not a collision. Groups keep the order the strings were given in, and
    come back in the order their first member was given.

    Two declared names in one group would be matched as one: every answer
    for either would be coded as the same category.
    """
    groups: dict[str, list[str]] = {}
    for v in values:
        members = groups.setdefault(
            fold(v, case_sensitive=case_sensitive, strip_whitespace=strip_whitespace),
            [],
        )
        if v not in members:
            members.append(v)
    return [tuple(m) for m in groups.values() if len(m) > 1]


def describe_folding(*, case_sensitive: bool, strip_whitespace: bool) -> str:
    """One sentence saying what ``fold`` ignores, for error messages."""
    ignored = [
        what for what, on in (
            ("case", not case_sensitive),
            ("spaces at either end", strip_whitespace),
        ) if on
    ]
    if not ignored:
        return "Matching is exact."
    return f"Matching ignores {' and '.join(ignored)}."


# --------------------------------------------------- Strings to codes #


def build_lookup(
    category_names: tuple[str, ...],
    missing_values: tuple[str, ...],
    value_map:      dict[str, str],
    empty:          int,
    *,
    case_sensitive:   bool,
    strip_whitespace: bool,
) -> tuple[dict[str, int], dict[str, str]]:
    """
    One folded string to one integer code.

    Returns the lookup and, alongside it, a note of where each entry came
    from -- ``'category'``, ``'missing'`` or ``'repair'`` -- so a report can
    attribute a cell to the rule that caught it rather than only counting
    outcomes.

    Repairs are added last and win. Somebody who writes a repair for a string
    that is also a category name has said something contradictory, but the more
    specific instruction is the one they wrote deliberately.
    """
    def folded(v: str) -> str:
        return fold(v, case_sensitive=case_sensitive, strip_whitespace=strip_whitespace)

    lookup: dict[str, int] = {}
    origin: dict[str, str] = {}

    for index, name in enumerate(category_names):
        lookup[folded(name)] = index
        origin[folded(name)] = "category"

    for marker in missing_values:
        lookup[folded(marker)] = empty
        origin[folded(marker)] = "missing"

    for written, meant in value_map.items():
        lookup[folded(written)] = category_names.index(meant)
        origin[folded(written)] = "repair"

    return lookup, origin


# Characters that look like an ASCII one and that NFKC leaves alone: dashes
# and the minus sign, and Cyrillic and Greek letters drawn like Latin ones
_LOOKALIKES = str.maketrans({
    "\u2010": "-", "\u2011": "-", "\u2012": "-", "\u2013": "-",
    "\u2014": "-", "\u2212": "-",
    # Cyrillic
    "\u0430": "a", "\u0435": "e", "\u043e": "o", "\u0440": "p",
    "\u0441": "c", "\u0443": "y", "\u0445": "x", "\u0456": "i",
    "\u0458": "j", "\u0410": "A", "\u0412": "B", "\u0415": "E",
    "\u041a": "K", "\u041c": "M", "\u041d": "H", "\u041e": "O",
    "\u0420": "P", "\u0421": "C", "\u0422": "T", "\u0425": "X",
    # Greek
    "\u03bf": "o", "\u039f": "O", "\u0391": "A", "\u0392": "B",
    "\u0395": "E", "\u0396": "Z", "\u0397": "H", "\u0399": "I",
    "\u039a": "K", "\u039c": "M", "\u039d": "N", "\u03a1": "P",
    "\u03a4": "T", "\u03a5": "Y", "\u03a7": "X",
})


def lookalike_of(
    value: str,
    known: Sequence[str],
    *,
    case_sensitive: bool,
    strip_whitespace: bool,
) -> str | None:
    """
    The known string that ``value`` only looks like, or None.

    ``"\u22121"`` (a minus sign, not a hyphen) looks like ``"-1"``, and a
    Cyrillic ``"\u043e"`` like a Latin ``"o"``. Both strings are compared
    folded. An ASCII value looks like nothing: its difference from a known
    string is one a reader can see.
    """
    if value.isascii():
        return None
    plain = unicodedata.normalize("NFKC", value).translate(_LOOKALIKES)
    plain = fold(
        plain, case_sensitive=case_sensitive, strip_whitespace=strip_whitespace
    )
    return plain if plain != value and plain in known else None


def name_characters(value: str) -> str:
    """
    The non-ASCII characters in ``value``, each by code point and name.

    ``"\u22121"`` gives ``"U+2212 MINUS SIGN"``. A character that repeats is
    named once.
    """
    odd = [c for c in dict.fromkeys(value) if not c.isascii()]
    return " and ".join(
        f"U+{ord(c):04X} {unicodedata.name(c, 'UNNAMED')}" for c in odd
    )
