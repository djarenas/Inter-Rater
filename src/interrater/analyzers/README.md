# Analyzers

Each analyzer takes a Ratings object and a config, validates both, and
provides `estimate()`, which returns a result object. An analyzer is built
once: its constructor validates, applies any injection, and builds the
profiles and the weights. That is what `estimate()` and `hypothesis_test()`
read.

The data objects it consumes (Ratings, configs) are frozen.


## Hierarchy

The analyzer tree splits at the second level by how each coefficient treats
rater identity:

```
Analyzer (ABC)
  │
  ├── GroupAnalyzer (ABC)
  │   │   Coefficients that discard rater identity.
  │   │   Read a counts matrix (NijMatrix): how many raters put
  │   │   each subject in each category, not which rater said what.
  │   │
  │   ├── FleissKappaAnalyzer        (weighted form)
  │   ├── BrennanPredigerAnalyzer    (weighted form)
  │   ├── KrippendorffAlphaAnalyzer  (weighted form)
  │   ├── GwetAC1Analyzer            (weighted form, AC2)
  │   └── ScottPiAnalyzer
  │
  └── IndividualMarginalAnalyzer (ABC)
      │   Coefficients that keep rater identity.
      │   Read the ratings array column by column (from the
      │   EstimatorInput): each rater's own category distribution
      │   enters the chance term separately.
      │
      ├── CohenKappaAnalyzer         (weighted form)
      ├── CongerKappaAnalyzer
      └── LightKappaAnalyzer
```

The splits are conceptual and not just code organization: Group
coefficients treat all raters as interchangeable; they pool the raters into
one distribution; individual marginal coefficients use each rater's own
rates. Therefore, each branch requires some tweaks in its logic.


## What each level does

### Analyzer (base)

- Stores Ratings and config
- Builds the BalanceProfile and the RaterProfile from the ratings
- Builds `estimator_input`: the ratings array, K from the semantics, and the
  weights (read from the semantics only if the coefficient accepts them).
  The point and every resample are computed from it
- Writes `estimate()` once for every coefficient (see below), with the one
  `_compute_ci` it uses

### GroupAnalyzer

- Validates that the config is a GroupCoefficientConfig
- Enforces balance constraints when `config.balanced_data_only=True`

### IndividualMarginalAnalyzer

- Validates that the config is an IndividualMarginalConfig

### Leaf analyzers (e.g. FleissKappaAnalyzer)

- Validate their own config type (FleissKappaConfig, etc.)
- A coefficient with a weighted form sets `_ACCEPTS_WEIGHTS = True`, so
  Analyzer reads the weights from the semantics
  (`Weights.build_from_categories`); the others refuse ordered or weighted
  semantics
- Supply only what is specific to their coefficient: the coefficient itself
  (`_estimate_from_input`, one line calling its agreement function), the
  result it is packaged into (`_result`), its label in hypothesis test
  results (`_COEFFICIENT_KEY`), and, for Cohen, Scott and Fleiss, its
  published null variance (`_null_variance`), which the parametric
  interval and the parametric null test both read


## The estimate() flow

`estimate()` has the same flow for every coefficient; it is written once in the
`Analyzer` base class:

1. **Point estimate.** Use helper method
   `_estimate_from_input(self.estimator_input)`.
2. **Bootstrap loop.** Resample subjects with replacement
   (`estimator_input.take_subjects`) and call `_estimate_from_input` on each
   resample. Every resample keeps K and the weights. The bootstrap uses the
   same function as the point, so the two cannot drift apart.
3. **Confidence interval.** Percentile or BCa from the draws; for
   `parametric_null`, `_parametric_null_interval` instead, with no draws.
4. **Return result.** `_result(point, ci)` packages everything (the interval
   holds the draws) into the coefficient's frozen result object.

Since a leaf analyzer writes only the coefficient-specific pieces, steps 2
and 3 need only `_estimate_from_input` from it.

`_result` is separate from the rest so that a permutation analysis, which
bootstraps each pair or subset with its own seeds, can package a unit's
point, interval and draws through the same method and get a result built and
checked the same way.

```python
analyzer = FleissKappaAnalyzer(ratings, config)
result = analyzer.estimate()

result.point_estimate      # 0.430
result.confidence_interval # BootstrapCIResult, not a tuple of two floats
result.ci_method           # "percentile"
result.balance_profile     # BalanceProfile(...)

print(result.confidence_interval)
# [0.316, 0.534] (95% CI, method: percentile, n=1000)
```


## The hypothesis_test() flow

`hypothesis_test()` is written once, on `Analyzer`. The constructor builds a
tester from `config.hypothesis_test_config` (one tester per
`tester_method`), and the tester checks the data then, so a test that cannot
run on these ratings is refused before anything is computed.
`hypothesis_test()` calls the tester's `run()`. See `hypothesis_testers/`.

The bootstrap draws are computed once and kept (`_bootstrap_draws`), so the
interval and the bootstrap Wald test read the same array.


## Confidence interval methods

The intervals are computed in `ci_methods.py` and returned as a
`BootstrapCIResult` (or a `ParametricCIResult`), which records the bounds and
also the method that actually ran, how many draws failed, and whether there
were enough of them.

- **Percentile** (`ci_method="percentile"`): the alpha/2 and 1 - alpha/2
  quantiles of the usable bootstrap draws. No correction. If percentile
  cannot run, there is no interval.
- **BCa** (`ci_method="bca"`): Efron & Tibshirani (1986). Percentile with two
  corrections: `z0` for a bootstrap distribution not centered on the point,
  and the acceleration `a` for a standard error that changes with the
  coefficient. `a` is computed from the leave-one-subject-out estimates, not
  from the draws. When either correction is unavailable, BCa steps down to
  plain percentile and `method_used` says so.
- **Parametric null** (`ci_method="parametric_null"`): the closed-form null
  variance (Fleiss, Nee & Landis 1979 for Fleiss' kappa; Fleiss, Cohen &
  Everitt 1969 for Cohen's). It assumes coefficient = 0, and both papers
  give it for testing, not for an interval around a non-zero estimate. It is
  kept so that such an interval can be reproduced or compared against. Only
  Cohen, Scott and Fleiss have one; the other configs refuse it.

Draws whose coefficient is undefined are left out and counted (`n_failed`).
An interval with fewer usable draws than Efron & Tibshirani's rough minimum
(1000 for BCa, 250 for percentile) says so when printed:

```
[0.339, 0.551] (95% CI, method: bca, n=50, 50 usable, 1000 recommended)
```

Why the code does it this way (where `a` comes from, when BCa falls back,
the zero-spread test): the `ci_methods.py` docstring. The checks against
published answers, and how the interval objects report themselves: the
`intermediates/results/ci_results` README.


## Subfolders

### `agreement_functions/`

Pure functions that compute each coefficient from its inputs. Called inside
bootstrap loops thousands of times, they do no validation, no resampling and
no CI computation. They take a counts matrix (or estimator input) and return
a float.

See `agreement_functions/README.md`.

### `resampling_functions/`

Generators that yield resamples: subject bootstrap and jackknife (yielding
EstimatorInputs), the three permutation shuffles and the two Monte Carlo
guessing draws (yielding arrays). All return iterators; this saves memory
during resamples (one held at a time).

See `resampling_functions/README.md`.

### `permutation_analysis/`

Permutation analyses run a coefficient across subsets of the rater panel.
They are standalone, not in the Analyzer tree. An Analyzer computes one
coefficient on one data slice. A permutation analysis enumerates subsets
(pairs, leave-one-out, arbitrary k), calls an estimator on each, and builds
each unit's result with the coefficient's own analyzer.

Leave-one-rater-out is subset permutation at k = n_raters - 1: `subset_k: 3`
on a 4-rater panel gives the coefficient without each rater in turn, with its
interval and its subject count. The `rater_jackknife` config flag, which
would report this on the analyzer's own result, is refused for now.

See `permutation_analysis/README.md`.

### `hypothesis_testers/`

One tester per `tester_method`, in a tree that matches the hypothesis test
configs and results: the z-tests (parametric null, bootstrap Wald) and the
tests that draw their null (permutation, Monte Carlo). The choice of tester
is the choice of H₀, and each result states its H₀.

See `hypothesis_testers/README.md`.

### `configs/`

Frozen dataclass configurations for every analyzer. The config hierarchy
mirrors the analyzer hierarchy and refuses, at construction, settings a
coefficient cannot use (e.g. `parametric_null` for a coefficient with no
null variance).

See `configs/README.md`.


## Other modules

### `coefficient_support.py`

Which coefficients each analysis method accepts, as sets of coefficient
names: `PAIRWISE_PERMUTATION_COEFFICIENTS`,
`SUBSET_PERMUTATION_COEFFICIENTS`, `ALL_COEFFICIENTS`,
`PARAMETRIC_NULL_COEFFICIENTS` and `WEIGHTED_PARAMETRIC_NULL_COEFFICIENTS`.
The configs check against them.

### `ci_methods.py`

`percentile_ci()` and `bca_ci()`, both returning a `BootstrapCIResult`. See
the confidence interval methods section above. BCa is checked against the
worked example in Efron & Tibshirani (1986) in
`tests/test_analyzers/test_ci_methods.py` (`TestEfronLawSchool`).

### `variance_functions.py`

Closed-form variance formulas from the statistical literature, the
`NullVariance` record an analyzer returns from `_null_variance()`, and the
balance and weights rule they share (`parametric_null_problem`). Used for
parametric null CIs and the parametric null test.


## Design principles

**Built once, then read.** An analyzer applies any injection and builds its
profiles and weights in its constructor. After that nothing changes it;
`estimate()` and `hypothesis_test()` only read what it holds.

**Data objects are read-only.** Ratings and its semantics refuse any
change once built, and configs are frozen dataclasses. An analyzer that
injects raters builds a new Ratings; the one it was given is never
changed.

**Validation flows upward.** Each class calls `super().__init__()` first
and wraps it, so a parent's error carries every prefix above it. Each level
trusts that its parent has validated what it is responsible for.

**Agreement functions are hot-path code.** They run inside bootstrap loops
(thousands of calls), so they do no validation. All checking happens once,
before the loop, in the analyzer.

**Resampling is separated from computation.** Resampling functions yield
resamples (EstimatorInputs or arrays). Agreement functions compute
coefficients from an EstimatorInput. The analyzer composes them.

**A step that drops raters measures only what is left.** A pair, a subset,
or the panel without one rater computes its point, and resamples, only on
the subjects still rated by at least two of its raters. With fewer than two
such subjects, or a rater who rated none of them, it has no coefficient and
says why. The rule is written once (`subset_problem` in
`permutation_analysis/rater_combinations.py`) and every such step calls it;
see `permutation_analysis/README.md`.
