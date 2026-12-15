"""
A figure of the paper: which raters rated which subjects in SR1.

The overlap plot of the main screening round of SR1 (1617 abstracts, four
reviewers), drawn by ``RaterProfilePlotter``.

Run from the repository root:

    python analyses/paper_figures/sr1_overlap.py

Writes ``figures/sr1_overlap.pdf`` and ``.png``. Dependencies: the
package, pandas, matplotlib.
"""

from __future__ import annotations

import matplotlib.pyplot as plt

from interrater import RaterProfilePlotter

from common import load, save


def main():
    ratings = load("SR1_OSF2018", "SR1_main", "SR1_main_data.txt",
                   tab_separated=True)
    fig, ax = plt.subplots(figsize=(4.6, 4.0))
    RaterProfilePlotter.build_from_ratings(ratings).draw_overlap(ax=ax)
    save(fig, "sr1_overlap")


if __name__ == "__main__":
    main()
