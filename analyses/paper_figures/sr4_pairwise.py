"""
A figure of the paper: every pair of SR4's raters, under four coefficients.

Four panels drawn by ``plot_pairwise_permutation``: Cohen's kappa, Scott's
pi, Gwet's AC1 and Brennan-Prediger, each with 95% percentile intervals from
4000 draws (seed 42) and a correlated bootstrap of the mean over pairs. Each
analysis is also printed.

Run from the repository root:

    python analyses/paper_figures/sr4_pairwise.py

Writes ``figures/sr4_pairwise.pdf`` and ``.png``. Dependencies: the
package, pandas, matplotlib.
"""

from __future__ import annotations

import matplotlib.pyplot as plt

from interrater import (
    PairwisePermutationAnalysis, PairwisePermutationConfig,
    plot_pairwise_permutation,
)

from common import load, save


COEFFICIENT_CONFIG = dict(n_resamples=4000, alpha=0.05, random_state=42,
                          ci_method="percentile")
TITLES = {
    "cohen_kappa": "(a) Cohen's κ",
    "scotts_pi": "(b) Scott's π",
    "gwet_ac1": "(c) Gwet's AC1",
    "brennan_prediger": "(d) Brennan–Prediger",
}


def main():
    ratings = load("SR4_FIS_CVD", "SR4", "SR4_data.txt", tab_separated=True)
    fig, axes = plt.subplots(2, 2, figsize=(8.5, 7.6))
    for ax, (coefficient, title) in zip(axes.flat, TITLES.items()):
        config = PairwisePermutationConfig.build_from_dict(dict(
            coefficient_to_compute=coefficient,
            config_of_coefficient=dict(COEFFICIENT_CONFIG),
            bootstrap_mean_config=dict(method="correlated"),
        ))
        result = PairwisePermutationAnalysis(ratings, config).run()
        print(result)
        plot_pairwise_permutation(result, ax=ax)
        ax.set_title(title)
    fig.tight_layout()
    save(fig, "sr4_pairwise")


if __name__ == "__main__":
    main()
