"""
A figure of the paper: how many raters rated each subject.

The balance plot of ``Synthetic_with_drops``, a made-up screening in which
the cleaner drops three raters and five subjects, drawn by
``BalanceProfilePlotter``.

Run from the repository root:

    python analyses/paper_figures/balance_with_drops.py

Writes ``figures/balance_with_drops.pdf`` and ``.png``. Dependencies: the
package, pandas, matplotlib.
"""

from __future__ import annotations

import matplotlib.pyplot as plt

from interrater import BalanceProfilePlotter

from common import load, save


def main():
    ratings = load("Synthetic_with_drops", "synthetic_with_drops",
                   "synthetic_with_drops_data.csv")
    fig, ax = plt.subplots(figsize=(4.6, 3.4))
    BalanceProfilePlotter.build_from_ratings(ratings).draw(ax=ax)
    save(fig, "balance_with_drops")


if __name__ == "__main__":
    main()
