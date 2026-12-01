"""
Synthetic_with_drops: the cleaner drops raters and subjects over three passes.

A made-up screening of 30 abstracts by 8 reviewers. eve screened one
abstract, fay and gil two each, overlapping in a chain, and two abstracts
fall short from the start. Within a pass the cleaner judges raters first,
then subjects on what the raters left, so the drops run:

- pass 1: eve (1 rating), then abstract_01 (only fay left), abstract_04
  (nobody) and abstract_05 (bob only);
- pass 2: fay, down to 1 rating because abstract_01 went, then abstract_02
  (only gil left);
- pass 3: gil, down to 1 rating because abstract_02 went, then abstract_03
  (only ann left);
- pass 4: nothing.

These tests pin that sequence, and the report's account of it, to the file.
The dataset is documented in example_data/README.md, and its printed
cleaning report is the worked example in reports/README.md.
"""

from pathlib import Path

import pandas as pd
import pytest

from interrater.cleaners import CleanerConfig, RatingsCleaner
from interrater.semantics.ratings_semantics import RatingsSemantics

from conftest import DROPS_DIR

_REPORTS_README = (
    Path(__file__).resolve().parents[2]
    / "src" / "interrater" / "reports" / "README.md"
)

_PREFIX = "synthetic_with_drops_"


@pytest.fixture(scope="module")
def cleaner():
    df = pd.read_csv(DROPS_DIR / f"{_PREFIX}data.csv", dtype=str)
    return RatingsCleaner(
        df,
        RatingsSemantics.build_from_yaml(str(DROPS_DIR / f"{_PREFIX}semantics.yaml")),
        config=CleanerConfig.build_from_yaml(
            str(DROPS_DIR / f"{_PREFIX}cleaner_config.yaml")
        ),
    )


@pytest.fixture(scope="module")
def drops(cleaner):
    return cleaner.report.drops


class TestTheCascade:

    def test_passes(self, drops):
        """(raters, subjects) dropped per pass; the last drops nothing."""
        assert [(p.n_raters, p.n_subjects) for p in drops.passes] == [
            (1, 3), (1, 1), (1, 1), (0, 0),
        ]

    def test_dropped_raters_and_what_they_held(self, drops):
        """fay and gil held 2 each in the file, 1 when the pass removed them."""
        assert drops.dropped_raters == {"eve": 1, "fay": 1, "gil": 1}

    def test_dropped_subjects(self, drops):
        assert drops.dropped_subject_ids == (
            "abstract_01", "abstract_02", "abstract_03", "abstract_04",
            "abstract_05",
        )
        assert drops.dropped_subject_distribution == {0: 1, 1: 4}


class TestWhatIsKept:

    def test_shape_and_raters(self, cleaner):
        ratings = cleaner.ratings
        assert ratings.category_index.shape == (25, 5)
        assert tuple(ratings.semantics.raters) == (
            "ann", "bob", "cat", "dan", "eli",
        )

    def test_report_says_four_passes(self, cleaner):
        assert "settled after 4 passes" in str(cleaner.report)


class TestTheWorkedExample:

    def test_reports_readme_shows_the_real_report(self, cleaner):
        """The printed report in reports/README.md is this run's, verbatim."""
        text = _REPORTS_README.read_text()
        section = text.split("## A worked example", 1)[1]
        block = section.split("```\n", 2)[1]
        assert block.rstrip("\n") == str(cleaner.report).rstrip("\n")
