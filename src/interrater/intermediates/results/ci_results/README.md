# CI Results

Confidence intervals, with the information needed for interpretation.

Every class here descends from `CIResult`, which holds the two bounds and
the level they were taken at. The subclasses differ in what can go wrong on
the way to them.

```
CIResult (ABC)                      lower, upper, alpha, methods
├── BootstrapCIResult (ABC)         from resampling: draws and counts
│   ├── PercentileBootstrapCIResult bounds = quantiles of the draws
│   ├── BCABootstrapCIResult        point_estimate, jackknife, z0, acceleration
│   └── EmptyBootstrapCIResult      every draw failed: no bounds
└── ParametricCIResult              from a variance formula: no counts, no fallback
```

| Class                | What It Holds                                                                 | Why It Exists                                                             |
|----------------------|-------------------------------------------------------------------------------|---------------------------------------------------------------------------|
| `CIResult`           | lower, upper, alpha, method_intended, method_used; properties `is_defined`, `degraded`, `confidence_level`; method `as_tuple()` | What every interval has, whatever produced it.                            |
| `BootstrapCIResult`  | n_resamples, n_failed, draws; properties `n_usable`, `recommended_resamples`, `below_recommended_resamples`; methods `compute_draw_moments()`, `notes()` | A resampled interval, with its draws, what failed, and how many draws it ran on. Checks the draws against its counts. |
| `PercentileBootstrapCIResult` | method `compute_bounds()` | Percentile ran (asked for, or BCa fell back). Checks its bounds are the quantiles of its draws. |
| `BCABootstrapCIResult` | point_estimate, jackknife_estimates, acceleration, bias_correction; methods `compute_acceleration()`, `compute_bias_correction()`, `compute_bounds()` | BCa ran. Checks its acceleration, z0 and bounds follow from its jackknife, point estimate and draws. |
| `EmptyBootstrapCIResult` | | Every draw failed, so no method ran and there are no bounds. |
| `ParametricCIResult` | variance_source, variance_reference                                           | A closed-form interval. Nothing to fall back to.                          |

## Not panel results

`CIResult` does not descend from `PanelResult`. An interval holds no
coefficient name; a `PointEstimateResult` holds the interval. Only a BCa
interval holds a point estimate, the one its z0 was measured against. No
interval checks that the point estimate lies inside it: a strongly
bias-corrected BCa interval can sit entirely to one side of the estimate,
correctly. `PointEstimateResult` reports that case as
`point_outside_interval`.

## How an interval prints

`__str__` is abstract, so every subclass describes itself completely,
including anything that qualifies its bounds. Real output examples:

```
[0.481, 0.565] (95% CI, method: bca, n=1000)
[0.481, 0.565] (95% CI, method: percentile [bca requested], n=1000)
[0.481, 0.565] (95% CI, method: bca, n=1200, 12 failed)
[0.339, 0.551] (95% CI, method: bca, n=50, 50 usable, 1000 recommended)
[undefined] (95% CI, method: none [bca requested], n=200, all 200 failed)
[0.401, 0.639] (95% CI, method: parametric null, null variance of Fleiss, Nee & Landis (1979), Eq. 12; width assumes coefficient = 0, reproduction only)
```

Each stays on one line, because the holder prints it inside its own line.
The third example uses n=1200: a BCa run of exactly 1000 with one failure
has 999 usable draws, below the minimum, and would also print
`999 usable, 1000 recommended`.

## BootstrapCIResult

- **Failed draws.** A draw fails when its coefficient is undefined (for
  Cohen's, Scott's and Fleiss' kappa, for example, a resample with a single
  category drives Pe to 1). Failed draws are left out
  of the bounds and counted in `n_failed`. There is no threshold: whether
  failures matter depends on whether failing correlates with the
  coefficient's value, which a count cannot show.
- **What ran.** `method_intended` and `method_used` are both kept, so a BCa
  request that fell back says `percentile`. The fallback is complete: the
  bias correction is dropped too, and the bounds are plain quantiles.
  `method_used` is `None` when no draw was usable and nothing ran.
- **Too few draws.** Efron & Tibshirani (1986, §9, p. 72) give rough
  minimums:

  | method | rough minimum B |
  |--------|-----------------|
  | BCa or BC | 1000 |
  | percentile | 250 |
  | standard errors only | 25 |

  BCa needs more because it also estimates z0. An interval below the minimum
  for the method that ran prints `N usable, M recommended`. The comparison is
  against `n_usable`, not `n_resamples` (1000 draws with 900 failures is 100
  draws), and against the method that ran, not the one requested.
  `recommended_resamples` is `None` when nothing ran. Nothing is enforced: an
  interval from 50 draws is noisy, not invalid.

## ParametricCIResult

Its half-width comes from the null variance, the spread of the coefficient
when the true value is zero. That is right for a hypothesis test and wrong
for an interval around a non-zero estimate, so the interval is centred on the
estimate but scaled as if the estimate were zero. It is kept so that an
interval built from a published null variance can be reproduced or compared
against (Fleiss, Cohen & Everitt 1969, p. 324; Fleiss, Nee & Landis 1979,
p. 974).

It warns once at construction (there is one per analysis, and only when
someone chose `parametric_null`) and prints its caveat every time. The config
warns earlier, about the setting itself. The warning is raised after the
bounds are validated, so an interval that cannot exist raises instead of
being explained.

`BootstrapCIResult` and the analyzers do not warn about too few draws, to
prevent warning burnout: a pairwise run builds one interval per pair, and
fifteen identical warnings teach people to switch warnings off. Instead, a
note about too few draws goes in the printed line and in `summary()`.

## Checked against known answers

**BCa against Efron & Tibshirani (1986), Example 3, p. 71.** The law school
data: 15 schools, correlation between LSAT score and GPA. Reproduced in
`tests/test_analyzers/test_ci_methods.py` (`TestEfronLawSchool`), with the
data and published values in `tests/fixtures/efron1986_lawschool_*`.

| | point | `a` | `z0` | central 90% interval |
|---|---|---|---|---|
| published (B = 100,000) | .776 | -.0817 | -.0927 | [.43, .92] |
| this package (B = 10,000) | 0.776 | -0.0757 | -0.0773 | [0.44, 0.93] |

- The paper prints its fifteen empirical influence values. Fed directly into
  this package's formula for `a` (their eq. 8.5), they give -0.0817, the
  published value. The remaining difference in `a` comes from its input:
  Efron uses the infinitesimal jackknife (their eq. 10.11), this package the
  delete-one jackknife (their eq. 10.8).
- The published interval is 90%, so `alpha=0.10`; a 95% interval will look
  wrong against it.
- The paper used B = 100,000, "about 100 times more than actually
  necessary"; at 10,000 the bounds move by about .01 and z0 by about .015.

## Where the minimums live

`MIN_RESAMPLES_PERCENTILE` and `MIN_RESAMPLES_BCA` are defined in
`bootstrap_ci_result.py`, since the interval reports against them, and
re-exported by `analyzers/ci_methods.py` so a caller there does not have to
reach into this package.

## Dependencies

- `not_computed` (NotComputed)
- `numpy`
- `scipy.stats.norm`, imported inside the BCa methods

The formulas live in the interval classes, and `analyzers/ci_methods.py`
calls them.

## References

- Efron, B. & Tibshirani, R. 1986. "Bootstrap Methods for Standard Errors,
  Confidence Intervals, and Other Measures of Statistical Accuracy."
  *Statistical Science* 1(1): 54-77. §9 p. 72 for the resample minimums;
  eq. 8.5 for the acceleration; Example 3 p. 71 for the law school check.
- Fleiss, J. L., Cohen, J. & Everitt, B. S. 1969. "Large Sample Standard
  Errors of Kappa and Weighted Kappa." *Psychological Bulletin* 72(5):
  323-327. p. 324: the null variance for testing, a separate one for
  confidence limits.
- Fleiss, J. L., Nee, J. C. M. & Landis, J. R. 1979. "Large Sample Variance
  of Kappa in the Case of Different Sets of Raters." *Psychological
  Bulletin* 86(5): 974-977. p. 974: the null variance, valid when the null
  hypothesis is true.
