"""
Compare the package's bootstrap intervals with scipy.stats.bootstrap.

For five datasets, the package's percentile and BCa intervals are compared
with SciPy's on the same cleaned ratings. The SciPy side computes each
coefficient with its own NumPy code, from the published formulas, on
resampled subject indices; only the cleaned ratings come from the package.

Each interval is built under five seeds with 10,000 draws on each side. The
bounds are compared through their means across seeds: ``d_lo`` and ``d_hi``
are the differences, and ``z_lo`` and ``z_hi`` divide each by its Monte Carlo
standard error. ``point_diff`` checks the two point estimates against each
other.

Output: ``results.csv`` beside this script, one row per (dataset, method).

Run from the repository root:

    python analyses/bootstrap_vs_scipy/measure.py

About two minutes. Dependencies: the package, numpy, pandas, scipy.
"""

from __future__ import annotations

import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import interrater as ir


HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
EXAMPLES = REPO / "example_data"
OUT = HERE / "results.csv"

N_RESAMPLES = 10_000
SEEDS = [1, 2, 3, 4, 5]
METHODS = [("percentile", "percentile"), ("bca", "BCa")]  # (package, SciPy)


# -- Data ------------------------------------------------------------------- #

def clean(folder: str, stem: str, data: str, tab_separated: bool = True):
    """The cleaned ratings of one example dataset."""
    path = EXAMPLES / folder
    semantics = ir.RatingsSemantics.build_from_yaml(
        path / f"{stem}_semantics.yaml")
    config = ir.CleanerConfig.build_from_yaml(
        path / f"{stem}_cleaner_config.yaml")
    if tab_separated:
        frame = pd.read_csv(path / data, sep="\t", header=None, dtype=str)
    else:
        frame = pd.read_csv(path / data, dtype=str)
    return ir.RatingsCleaner(frame, semantics, config=config).ratings


def two_raters(ratings, columns, names, categories):
    """Two raters of a cleaned panel, as their own Ratings."""
    semantics = ir.RatingsSemantics.build_from_dict(dict(
        raters=names,
        categories=dict(kind="unordered", names=categories),
        n_subjects=ratings.n_subjects,
        unique_subjects=True,
    ))
    return ir.Ratings(ratings.category_index[:, columns], semantics)


def biopsy_first_100():
    """Readers 1 and 2 of the biopsy panel, first 100 subjects."""
    path = EXAMPLES / "Statistical_background" / "biopsy_panel"
    frame = pd.read_csv(path / "biopsy_panel_data.csv", dtype=str)
    frame = frame[["subject_id", "reader01", "reader02"]].head(100)
    semantics = ir.RatingsSemantics.build_from_dict(dict(
        raters=["reader01", "reader02"],
        categories=dict(kind="unordered", names=["cancer", "healthy"]),
        n_subjects=100,
        unique_subjects=True,
    ))
    config = ir.CleanerConfig.build_from_yaml(
        path / "biopsy_panel_cleaner_config.yaml")
    return ir.RatingsCleaner(frame, semantics, config=config).ratings


# -- Coefficients written independently of the package ---------------------- #
# X is subjects x raters of category indices; every design here is complete.

def counts(X: np.ndarray, K: int) -> np.ndarray:
    """Subjects x categories: how many raters chose each category."""
    return np.stack([(X == j).sum(axis=1) for j in range(K)], axis=1)


def fleiss(X: np.ndarray, K: int) -> float:
    """Fleiss' kappa (Fleiss, 1971)."""
    nij = counts(X, K)
    n = nij.sum(axis=1)[0]
    po = ((nij * (nij - 1)).sum(axis=1) / (n * (n - 1))).mean()
    pj = nij.sum(axis=0) / nij.sum()
    pe = (pj ** 2).sum()
    return (po - pe) / (1 - pe)


def ac1(X: np.ndarray, K: int) -> float:
    """Gwet's AC1 (Gwet, 2008)."""
    nij = counts(X, K)
    n = nij.sum(axis=1)[0]
    po = ((nij * (nij - 1)).sum(axis=1) / (n * (n - 1))).mean()
    pj = (nij / n).mean(axis=0)
    pe = (pj * (1 - pj)).sum() / (K - 1)
    return (po - pe) / (1 - pe)


def cohen(X: np.ndarray, K: int) -> float:
    """Cohen's kappa (Cohen, 1960)."""
    a, b = X[:, 0], X[:, 1]
    po = (a == b).mean()
    pa = np.array([(a == j).mean() for j in range(K)])
    pb = np.array([(b == j).mean() for j in range(K)])
    pe = (pa * pb).sum()
    return (po - pe) / (1 - pe)


# -- Comparison ------------------------------------------------------------- #

def cases():
    """(label, ratings, NumPy coefficient, analyzer class, config class)."""
    sr4 = clean("SR4_FIS_CVD", "SR4", "SR4_data.txt")
    return [
        ("SR3, Fleiss", clean("SR3_JGIM2019", "SR3", "SR3_data.txt"),
         fleiss, ir.FleissKappaAnalyzer, ir.FleissKappaConfig),
        ("SR1 pilot, Fleiss",
         clean("SR1_OSF2018", "SR1_prelim", "SR1_prelim_data.csv",
               tab_separated=False),
         fleiss, ir.FleissKappaAnalyzer, ir.FleissKappaConfig),
        ("SR4 rater1-rater3, Cohen",
         two_raters(sr4, [1, 3], ["rater1", "rater3"], ["1", "-1"]),
         cohen, ir.CohenKappaAnalyzer, ir.CohenKappaConfig),
        ("Biopsy 100, Cohen", biopsy_first_100(),
         cohen, ir.CohenKappaAnalyzer, ir.CohenKappaConfig),
        ("SR5, AC1", clean("SR5_SciRep2020", "SR5", "SR5_data.txt"),
         ac1, ir.GwetAC1Analyzer, ir.GwetAC1Config),
    ]


def package_intervals(ratings, analyzer, config_class, method):
    """The package's interval under each seed, and its last result."""
    bounds = []
    for seed in SEEDS:
        settings = dict(n_resamples=N_RESAMPLES, alpha=0.05,
                        random_state=seed, ci_method=method)
        if config_class is not ir.CohenKappaConfig:
            settings["balanced_data_only"] = False
        result = analyzer(
            ratings, config_class.build_from_dict(settings)).estimate()
        ci = result.confidence_interval
        # A fallback (BCa to percentile) would compare the wrong method
        assert ci.method_used == ci.method_intended, (
            ci.method_used, ci.method_intended)
        bounds.append((float(ci.lower), float(ci.upper)))
    return np.array(bounds), result


def scipy_intervals(X, K, coefficient, method):
    """SciPy's interval under each seed, resampling subjects."""
    bounds = []
    for seed in SEEDS:
        out = stats.bootstrap(
            (np.arange(X.shape[0]),),
            lambda idx: coefficient(X[idx], K),
            n_resamples=N_RESAMPLES, method=method, vectorized=False,
            confidence_level=0.95, random_state=seed,
        )
        ci = out.confidence_interval
        bounds.append((ci.low, ci.high))
    return np.array(bounds)


def main():
    warnings.simplefilter("ignore")
    print(f"interrater {ir.__version__} from {Path(ir.__file__).parent}")

    rows = []
    for label, ratings, coefficient, analyzer, config_class in cases():
        X = np.asarray(ratings.category_index)
        K = ratings.n_categories
        assert (X >= 0).all(), f"{label}: complete designs only"
        point_numpy = coefficient(X, K)

        for method, scipy_method in METHODS:
            start = time.time()
            pkg, result = package_intervals(
                ratings, analyzer, config_class, method)
            sp = scipy_intervals(X, K, coefficient, scipy_method)
            rows.append(dict(
                case=label, method=method,
                point_ir=result.point_estimate, point_np=point_numpy,
                ir_lo=pkg[:, 0].mean(), ir_hi=pkg[:, 1].mean(),
                ir_lo_sd=pkg[:, 0].std(ddof=1), ir_hi_sd=pkg[:, 1].std(ddof=1),
                sp_lo_mean=sp[:, 0].mean(), sp_hi_mean=sp[:, 1].mean(),
                sp_lo_min=sp[:, 0].min(), sp_lo_max=sp[:, 0].max(),
                sp_hi_min=sp[:, 1].min(), sp_hi_max=sp[:, 1].max(),
                sp_lo_sd=sp[:, 0].std(ddof=1), sp_hi_sd=sp[:, 1].std(ddof=1),
                secs=round(time.time() - start, 1),
            ))
            print(f"{label}, {method}: {rows[-1]['secs']} s", flush=True)

    df = pd.DataFrame(rows)
    n = len(SEEDS)
    df["d_lo"] = df.ir_lo - df.sp_lo_mean
    df["d_hi"] = df.ir_hi - df.sp_hi_mean
    df["z_lo"] = df.d_lo / np.sqrt((df.ir_lo_sd**2 + df.sp_lo_sd**2) / n)
    df["z_hi"] = df.d_hi / np.sqrt((df.ir_hi_sd**2 + df.sp_hi_sd**2) / n)
    df["mc_sd"] = df[["ir_lo_sd", "sp_lo_sd", "ir_hi_sd", "sp_hi_sd"]].mean(
        axis=1)
    df["point_diff"] = (df.point_ir - df.point_np).abs()

    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 30)
    print("max point diff:", df.point_diff.max())
    print(df[["case", "method", "point_ir", "ir_lo", "sp_lo_mean", "d_lo",
              "z_lo", "ir_hi", "sp_hi_mean", "d_hi", "z_hi", "mc_sd"]]
          .round(4).to_string(index=False))
    df.to_csv(OUT, index=False)


if __name__ == "__main__":
    main()
