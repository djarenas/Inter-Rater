"""
A figure of the paper: the permutation nulls of three coefficients on SR1.

Three panels drawn by ``HypothesisTestPlotter``: (a) Fleiss' kappa, (b)
Gwet's AC1, (c) Brennan-Prediger, on the main screening round of SR1, each
with the settings in ``SR1_main_analyzer_config.yaml`` (5000 within-rater
shuffles, seed 42). The x axis runs from -0.15 to 1.0 in every panel, with a
dotted line at zero, so the three nulls can be compared: Fleiss' null sits
at zero, the other two do not. Each test is also printed.

Run from the repository root:

    python analyses/paper_figures/sr1_null_distributions.py

Writes ``figures/sr1_null_distributions.pdf`` and ``.png``. Dependencies:
the package, pandas, matplotlib.
"""

from __future__ import annotations

import warnings

import matplotlib.pyplot as plt

from interrater import (
    BrennanPredigerAnalyzer, BrennanPredigerConfig, FleissKappaAnalyzer,
    FleissKappaConfig, GwetAC1Analyzer, GwetAC1Config, HypothesisTestPlotter,
)

from common import EXAMPLES, load, save


PANELS = [
    (FleissKappaAnalyzer, FleissKappaConfig),
    (GwetAC1Analyzer, GwetAC1Config),
    (BrennanPredigerAnalyzer, BrennanPredigerConfig),
]


def main():
    warnings.simplefilter("ignore")
    ratings = load("SR1_OSF2018", "SR1_main", "SR1_main_data.txt",
                   tab_separated=True)
    config_path = EXAMPLES / "SR1_OSF2018" / "SR1_main_analyzer_config.yaml"

    fig, axes = plt.subplots(3, 1, figsize=(6.0, 8.6))
    for (analyzer, config_class), ax, tag in zip(PANELS, axes, "abc"):
        config = config_class.build_from_yaml(config_path)
        test = analyzer(ratings, config).hypothesis_test()
        print(test)
        # The default bins are too coarse for a discrete null (to-do, 2.3)
        HypothesisTestPlotter.build_from_result(test, bins=60).draw(ax=ax)
        ax.set_xlim(-0.15, 1.0)
        ax.axvline(0, color="0.4", lw=0.8, ls=":")
        ax.set_title(f"({tag}) " + ax.get_title())
        # The p-value box sits over the observed line, so it moves to the
        # empty middle of the axes. Remove once the plotter places it
        # (to-do, 2.3).
        for text in ax.texts:
            text.set_transform(ax.transAxes)
            text.set_position((0.25, 0.42))
            text.set_horizontalalignment("left")
            text.set_verticalalignment("top")
    fig.tight_layout()
    save(fig, "sr1_null_distributions")


if __name__ == "__main__":
    main()
