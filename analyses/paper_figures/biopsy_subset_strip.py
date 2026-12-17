"""
A figure of the paper: Fleiss' kappa over subsets of the biopsy panel.

Two panels drawn by ``plot_subset_strip``: (a) the eight readers, over
subsets of 2, 4, 6 and 8; (b) the same eight readers and three injected
guessers (``PooledInjector``, seed 42), over subsets of 2 to 10. Intervals
are 95% percentile from 4000 draws (seed 42), with a correlated bootstrap of
the mean. Each analysis is also printed.

Run from the repository root:

    python analyses/paper_figures/biopsy_subset_strip.py

About 25 minutes. Writes ``figures/biopsy_subset_strip.pdf`` and ``.png``.
Dependencies: the package, pandas, matplotlib.
"""

from __future__ import annotations

import matplotlib.pyplot as plt

from interrater import (
    PooledInjector, PooledInjectorConfig,
    SubsetPermutationAnalysis, SubsetPermutationConfig, plot_subset_strip,
)

from common import biopsy, save


READERS = [f"reader{i:02d}" for i in range(1, 9)]
COEFFICIENT_CONFIG = dict(n_resamples=4000, alpha=0.05, random_state=42,
                          ci_method="percentile", balanced_data_only=False)


def main():
    eight = biopsy(READERS, n_subjects=1000)
    eleven = PooledInjector(eight, PooledInjectorConfig.build_from_dict(
        dict(n_new_raters=3, random_state=42))).inject()

    fig, (a, b) = plt.subplots(2, 1, figsize=(6.0, 7.6))
    panels = [
        (a, eight, [2, 4, 6, 8], "(a) Eight readers"),
        (b, eleven, [2, 4, 6, 8, 10],
         "(b) The same eight readers and three injected guessers"),
    ]
    for ax, ratings, sizes, title in panels:
        config = SubsetPermutationConfig.build_from_dict(dict(
            coefficient_to_compute="fleiss_kappa",
            subset_k=sizes,
            # 4,000 resamples x up to 1,023 subsets, on purpose: panel (b) is
            # about 8.2 million evaluations, above the default guard of
            # 2 million
            max_evaluations=9_000_000,
            config_of_coefficient=dict(COEFFICIENT_CONFIG),
            bootstrap_mean_config=dict(method="correlated"),
        ))
        result = SubsetPermutationAnalysis(ratings, config).run()
        print(result)
        plot_subset_strip(result, ax=ax)
        # The single-subset label runs past the axes and shrinks the figure,
        # so it is removed. Remove this once the plotter fits it (to-do, 2.3).
        for text in list(ax.texts):
            if "reader" in text.get_text():
                text.remove()
        ax.set_title(title)
    fig.tight_layout()
    save(fig, "biopsy_subset_strip")


if __name__ == "__main__":
    main()
