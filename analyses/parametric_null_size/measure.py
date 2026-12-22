"""
How often does the Fleiss parametric_null test reject when H0 is true?

H0: raters rate independently at shared category rates, so Fleiss' kappa
is 0 in the population. Each draw is a complete table of N subjects by n
raters, every rating drawn independently at the given rates. The package's
test (null mean -1/(N(n - 1)), Fleiss, Nee & Landis 1979, Eq. 17) is run
through the public API at alpha = 0.05, "greater". The same draw is also
tested with the null mean -1/(Nn - 1), to separate the bias term from the
rest.

36 settings: N = 15, 20, 30, 40; n = 2, 3, 4; K = 2 at 50/50 and 30/70,
K = 3 uniform; 10,000 draws each, so the Monte Carlo SE is about 0.0025.
Draws with only one category are skipped (kappa is undefined there).

Result: the package's test rejects at 0.047 to 0.078 (median 0.064), above
0.05 by more than 2 SE in 30 of the 36 settings. With the null mean
-1/(Nn - 1) it rejects at 0.047 to 0.070 (median 0.056). The FNL bias term
explains part of the excess; the rest is the normal approximation of a
discrete statistic at small N.

Columns of results.csv: rates, N, n, draws (usable), size (the package's
test), mc_se, size_alt_mean (null mean -1/(Nn - 1)).

Run from the repository root:

    python analyses/parametric_null_size/measure.py

About 5 minutes on 2 cores. Seeds are fixed, so a rerun reproduces
results.csv exactly.
"""

import csv
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy import stats

from interrater import (
    FleissKappaAnalyzer,
    FleissKappaConfig,
    Ratings,
    RatingsSemantics,
    UnorderedCategories,
)

HERE = Path(__file__).resolve().parent
OUT = HERE / "results.csv"

N_SUBJECTS = (15, 20, 30, 40)
N_RATERS = (2, 3, 4)
RATES = {
    "K=2, 50/50": (0.5, 0.5),
    "K=2, 30/70": (0.3, 0.7),
    "K=3, uniform": (1 / 3, 1 / 3, 1 / 3),
}
N_DRAWS = 10000
ALPHA = 0.05
CONFIG = FleissKappaConfig.build_from_dict(
    {"hypothesis_test": {"tester_method": "parametric_null", "alpha": ALPHA}}
)
Z_CRIT = stats.norm.ppf(1 - ALPHA)


def run_setting(args):
    rates_name, n_subjects, n_raters, seed = args
    rates = RATES[rates_name]
    categories = UnorderedCategories(tuple(f"c{k}" for k in range(len(rates))))
    semantics = RatingsSemantics(raters=n_raters, categories=categories)
    rng = np.random.default_rng(seed)
    usable = rejected = rejected_alt = 0
    for _ in range(N_DRAWS):
        codes = rng.choice(len(rates), size=(n_subjects, n_raters), p=rates)
        if np.unique(codes).size < 2:
            continue
        result = FleissKappaAnalyzer(
            Ratings(codes.astype(np.int8), semantics), CONFIG
        ).hypothesis_test()
        usable += 1
        rejected += result.reject_null
        z_alt = (
            result.point_estimate + 1 / (n_subjects * n_raters - 1)
        ) / result.standard_error
        rejected_alt += z_alt > Z_CRIT
    size = rejected / usable
    return {
        "rates": rates_name,
        "N": n_subjects,
        "n": n_raters,
        "draws": usable,
        "size": round(size, 4),
        "mc_se": round(float(np.sqrt(size * (1 - size) / usable)), 4),
        "size_alt_mean": round(float(rejected_alt / usable), 4),
    }


def main():
    settings = [
        (rates_name, n_subjects, n_raters, seed)
        for seed, (rates_name, n_subjects, n_raters) in enumerate(
            (r, N, n) for r in RATES for N in N_SUBJECTS for n in N_RATERS
        )
    ]
    with Pool() as pool:
        rows = pool.map(run_setting, settings)
    with open(OUT, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    sizes = [row["size"] for row in rows]
    alts = [row["size_alt_mean"] for row in rows]
    print(f"size: {min(sizes)} to {max(sizes)}, median {np.median(sizes):.3f}")
    print(f"size_alt_mean: {min(alts)} to {max(alts)}, "
          f"median {np.median(alts):.3f}")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
