"""
A figure of the paper: SR3's three reviewers plus one injected rater per
panel, pair by pair.

Four panels drawn by ``plot_pairwise_permutation``, each SR3 with one more
rater: (a) one that sides with the majority, (b) one that picks a category
no reviewer chose, (c) one that draws from the reviewers' pooled category
rates, (d) one that flips a fair coin (declared 50/50). Pairwise
coefficients with 95% percentile intervals from 4000 draws (seed 42) and a
correlated bootstrap of the mean. Each panel's title gives the many-rater
coefficient of its four raters. Each analysis is also printed.

Run from the repository root, with Cohen's kappa by default or another
pairwise coefficient:

    python analyses/paper_figures/sr3_injected_grid.py
    python analyses/paper_figures/sr3_injected_grid.py gwet_ac1

Coefficients: cohen_kappa, scott_pi, gwet_ac1, brennan_prediger,
krippendorff_alpha. Writes ``figures/sr3_injected_grid.pdf`` and ``.png``,
with ``_<coefficient>`` added to the name for any but Cohen's kappa.
Dependencies: the package, pandas, matplotlib.
"""

from __future__ import annotations

import sys
import warnings

import matplotlib.pyplot as plt

from interrater import (
    BrennanPredigerAnalyzer, BrennanPredigerConfig, DistributionInjector,
    DistributionInjectorConfig, ExtremalInjector, ExtremalInjectorConfig,
    FleissKappaAnalyzer, FleissKappaConfig, GwetAC1Analyzer, GwetAC1Config,
    KrippendorffAlphaAnalyzer, KrippendorffAlphaConfig,
    PairwisePermutationAnalysis, PairwisePermutationConfig, PooledInjector,
    PooledInjectorConfig, plot_pairwise_permutation,
)

from common import load, save


# The panel coefficient shown in each title: the many-rater form of the
# pairwise one
PANEL = {
    "cohen_kappa": (FleissKappaAnalyzer, FleissKappaConfig, "Fleiss' κ"),
    "scott_pi": (FleissKappaAnalyzer, FleissKappaConfig, "Fleiss' κ"),
    "gwet_ac1": (GwetAC1Analyzer, GwetAC1Config, "AC1"),
    "brennan_prediger": (BrennanPredigerAnalyzer, BrennanPredigerConfig, "BP"),
    "krippendorff_alpha": (
        KrippendorffAlphaAnalyzer, KrippendorffAlphaConfig, "α"),
}
SEED = dict(n_new_raters=1, random_state=42)


def panel_coefficient(ratings, coefficient: str) -> float:
    """The many-rater coefficient of the whole panel, point estimate."""
    analyzer, config_class, _ = PANEL[coefficient]
    config = config_class.build_from_dict(dict(
        n_resamples=200, alpha=0.05, random_state=42, ci_method="percentile",
        balanced_data_only=True,
    ))
    return analyzer(ratings, config).estimate().point_estimate


def main():
    warnings.simplefilter("ignore")
    coefficient = sys.argv[1] if len(sys.argv) > 1 else "cohen_kappa"
    if coefficient not in PANEL:
        sys.exit(f"coefficient must be one of {list(PANEL)}, "
                 f"got {coefficient!r}")
    label = PANEL[coefficient][2]

    sr3 = load("SR3_JGIM2019", "SR3", "SR3_data.txt", tab_separated=True)
    extremal = ExtremalInjectorConfig.build_from_dict
    panels = [
        ("majority", ExtremalInjector(
            sr3, extremal(dict(SEED, strategy="majority"))).inject()),
        ("contrarian", ExtremalInjector(
            sr3, extremal(dict(SEED, strategy="contrarian"))).inject()),
        ("pooled rates", PooledInjector(
            sr3, PooledInjectorConfig.build_from_dict(dict(SEED))).inject()),
        ("coin flip", DistributionInjector(
            sr3, DistributionInjectorConfig.build_from_dict(
                dict(SEED, prevalences=(0.5, 0.5)))).inject()),
    ]
    config = PairwisePermutationConfig.build_from_dict(dict(
        coefficient_to_compute=coefficient,
        config_of_coefficient=dict(n_resamples=4000, alpha=0.05,
                                   random_state=42, ci_method="percentile"),
        bootstrap_mean_config=dict(method="correlated"),
    ))

    print(f"SR3 alone: {label} {panel_coefficient(sr3, coefficient):.3f}")
    fig, axes = plt.subplots(2, 2, figsize=(9.0, 7.6), sharey=True)
    for ax, (kind, ratings), tag in zip(axes.flat, panels, "abcd"):
        value = panel_coefficient(ratings, coefficient)
        print(f"SR3 + {kind}: {label} {value:.3f}")
        result = PairwisePermutationAnalysis(ratings, config).run()
        print(result)
        plot_pairwise_permutation(result, ax=ax)
        # The injected rater is relabelled by kind by hand until the plotter
        # has a compact-label option (to-do, 2.3)
        ax.set_xticks(ax.get_xticks())
        ax.set_xticklabels([
            kind if t.get_text() == "injected_rater0" else t.get_text()
            for t in ax.get_xticklabels()
        ])
        for text in ax.texts:
            if text.get_text() == "injected_rater0":
                text.set_text(kind)
        # Cohen's kappa keeps every pair above -0.35 on these panels; the
        # other coefficients put the contrarian's pairs near -1, so they need
        # the full range
        ax.set_ylim(*((-0.35, 1.0) if coefficient == "cohen_kappa"
                      else (-1.05, 1.05)))
        # sharey hides the right panels' numbers
        ax.tick_params(labelleft=True)
        ax.set_title(f"({tag}) + {kind}: {label} {value:.3f}")
    fig.tight_layout()
    name = "sr3_injected_grid"
    save(fig, name if coefficient == "cohen_kappa"
         else f"{name}_{coefficient}")


if __name__ == "__main__":
    main()
