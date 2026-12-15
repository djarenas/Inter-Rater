"""
A figure of the paper: the agreement profile of SR4.

Two panels drawn by ``AgreementProfilePlotter``: (a) each rater's share of
their ratings in each category, (b) specific agreement per category.

Run from the repository root:

    python analyses/paper_figures/sr4_agreement_profile.py

Writes ``figures/sr4_agreement_profile.pdf`` and ``.png``. Dependencies: the
package, pandas, matplotlib.
"""

from __future__ import annotations

import matplotlib.pyplot as plt

from interrater import AgreementProfilePlotter

from common import load, save


def main():
    ratings = load("SR4_FIS_CVD", "SR4", "SR4_data.txt", tab_separated=True)
    fig, (a, b) = plt.subplots(2, 1, figsize=(4.8, 6.9))
    plotter = AgreementProfilePlotter.build_from_ratings(ratings)
    plotter.draw_rater_marginals(ax=a)
    plotter.draw_specific_agreement(ax=b)
    a.set_title("(a) " + a.get_title())
    b.set_title("(b) " + b.get_title())

    # Stacked, the legend overlaps the x-label, so it moves below the axes
    # (9 is "upper center"). Remove once the plotter places it (to-do, 2.3).
    legend = b.get_legend()
    if legend is not None:
        legend.set_bbox_to_anchor((0.5, -0.22))
        legend._loc = 9

    fig.tight_layout()
    save(fig, "sr4_agreement_profile")


if __name__ == "__main__":
    main()
