"""
A figure of the paper: a bootstrap distribution and a permutation null.

(a) The bootstrap distribution behind Fleiss' kappa on the main screening
round of SR1, with the settings in ``SR1_main_analyzer_config.yaml``, drawn
by ``plot_bootstrap_distribution``. (b) The permutation null of Cohen's
kappa for readers 1 and 2 of the biopsy panel, first 100 subjects: two-sided,
5000 within-rater shuffles (seed 42), drawn by ``HypothesisTestPlotter``. Both
results are also printed.

Run from the repository root:

    python analyses/paper_figures/bootstrap_and_null.py

Writes ``figures/bootstrap_and_null.pdf`` and ``.png``. Dependencies:
the package, pandas, matplotlib.
"""

from __future__ import annotations

import matplotlib.pyplot as plt

from interrater import (
    CohenKappaAnalyzer, CohenKappaConfig, FleissKappaAnalyzer,
    FleissKappaConfig, HypothesisTestPlotter, plot_bootstrap_distribution,
)

from common import EXAMPLES, biopsy, load, save


def main():
    sr1 = load("SR1_OSF2018", "SR1_main", "SR1_main_data.txt",
               tab_separated=True)
    sr1_config = FleissKappaConfig.build_from_yaml(
        EXAMPLES / "SR1_OSF2018" / "SR1_main_analyzer_config.yaml")
    estimate = FleissKappaAnalyzer(sr1, sr1_config).estimate()

    pair = biopsy(["reader01", "reader02"], n_subjects=100)
    pair_config = CohenKappaConfig.build_from_dict(dict(
        n_resamples=4000, random_state=42, ci_method="percentile",
        hypothesis_test=dict(tester_method="within_rater_shuffle",
                             alternative="two-sided", n_resamples=5000,
                             random_state=42),
    ))
    test = CohenKappaAnalyzer(pair, pair_config).hypothesis_test()

    fig, (a, b) = plt.subplots(2, 1, figsize=(6.0, 8.6))
    plot_bootstrap_distribution(estimate, ax=a)
    a.set_title("(a) " + a.get_title())
    # The legend covers the BCa corrections box, so it moves below the axes
    # (9 is "upper center"). Remove once the plotter places it (to-do, 2.3).
    legend = a.get_legend()
    if legend is not None:
        legend.set_bbox_to_anchor((0.5, -0.32))
        legend._loc = 9
    # The default bins are too coarse for a discrete null: the shaded tail
    # bar straddles the observed line (to-do, 2.3).
    HypothesisTestPlotter.build_from_result(test, bins=60).draw(ax=b)
    b.set_title("(b) " + b.get_title())
    fig.tight_layout()
    save(fig, "bootstrap_and_null")

    print(estimate)
    print(test)


if __name__ == "__main__":
    main()
