"""
What the figure scripts share: where the data and the figures live, how a
dataset is read, and how a figure is saved.

Not run on its own. Each figure script beside it imports it.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from interrater import CleanerConfig, RatingsCleaner, RatingsSemantics


HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
EXAMPLES = REPO / "example_data"
FIGURES = HERE / "figures"
BIOPSY = EXAMPLES / "Statistical_background" / "biopsy_panel"


def load(folder: str, stem: str, data: str, tab_separated: bool = False):
    """
    The cleaned ratings of one example dataset.

    ``tab_separated`` is for the ``.txt`` files, which have no header row;
    the ``.csv`` files have one.
    """
    path = EXAMPLES / folder
    semantics = RatingsSemantics.build_from_yaml(
        path / f"{stem}_semantics.yaml")
    config = CleanerConfig.build_from_yaml(
        path / f"{stem}_cleaner_config.yaml")
    if tab_separated:
        frame = pd.read_csv(path / data, sep="\t", header=None, dtype=str)
    else:
        frame = pd.read_csv(path / data, dtype=str)
    return RatingsCleaner(frame, semantics, config=config).ratings


def biopsy(readers: list[str], n_subjects: int):
    """Some readers of the biopsy panel, on its first n_subjects subjects."""
    frame = pd.read_csv(BIOPSY / "biopsy_panel_data.csv", dtype=str)
    frame = frame[["subject_id"] + readers].head(n_subjects)
    semantics = RatingsSemantics.build_from_dict(dict(
        raters=readers,
        categories=dict(kind="unordered", names=["cancer", "healthy"]),
        n_subjects=n_subjects,
        unique_subjects=True,
    ))
    config = CleanerConfig.build_from_yaml(
        BIOPSY / "biopsy_panel_cleaner_config.yaml")
    return RatingsCleaner(frame, semantics, config=config).ratings


def save(fig, name: str) -> None:
    """Write the figure as PDF and PNG into figures/, then close it."""
    FIGURES.mkdir(exist_ok=True)
    fig.savefig(FIGURES / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(FIGURES / f"{name}.png", dpi=110, bbox_inches="tight")
    plt.close(fig)
