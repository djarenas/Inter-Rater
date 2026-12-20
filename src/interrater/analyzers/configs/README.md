# Analyzer Configurations

Every analyzer is configured by a frozen dataclass that declares its
decisions up front. One of their utilities is that they can be built from a
YAML file that can be easily archived, modified, and/or shown to
collaborators (or your future self).

The decisions include: number of bootstrap resamples, confidence level, CI
method, random seed, hypothesis testing, and injection.

Configurations were designed to load from YAML (`build_from_yaml`), but the
plain dicts (`build_from_dict`) option is also available. `summary()` reports
them.

## Principles taking advantage of the OOP

**Refuse nonsensical choices at construction.** A setting a coefficient
cannot use (e.g. `parametric_null` for a coefficient with no null variance)
is refused when the config is built, with a message saying why.
Requirements that depend on the data, such as weights from the semantics,
are checked by the analyzer. More obvious mistakes such as strings in
numbers, or negative numbers of bootstraps, are also refused this early with
easily traceable errors. The object is not built if mistakes are found.

**Validation flows up the inheritance.** Each class calls
`super().__post_init__()` first and wraps it, so a base-class error carries
every prefix above it:

```
[CohenKappaConfig] Error: [IndividualMarginalConfig] Error: [AnalyzerConfig] Error: …
```

A config built inside another from a dict (a `hypothesis_test` block, an
`injection` step, or the `config_of_coefficient` of a pairwise or subset
config) carries the outer config's prefix too, outer first:

```
[SubsetPermutationConfig] Error: [FleissKappaConfig] Error: [WithinRaterShuffleTestConfig] Error: …
```

**Versioned.** Every `summary()` includes `_package_version`.

## Hierarchy

```
AnalyzerConfig (base)
  ├── GroupCoefficientConfig
  │   ├── FleissKappaConfig
  │   ├── ScottPiConfig
  │   ├── GwetAC1Config
  │   ├── BrennanPredigerConfig
  │   └── KrippendorffAlphaConfig
  │
  └── IndividualMarginalConfig
      ├── CohenKappaConfig
      ├── CongerKappaConfig
      └── LightKappaConfig

PermutationConfig (abstract; holds a nested AnalyzerConfig)
  ├── PairwisePermutationConfig
  └── SubsetPermutationConfig

HypothesisTestConfig (abstract; one leaf per tester_method)
  ├── NormalTheoryTestConfig
  │   ├── ParametricNullTestConfig
  │   └── WaldTestConfig
  │       └── BootstrapWaldTestConfig
  └── SimulatedNullTestConfig
      ├── PermutationTestConfig
      │   ├── WithinRaterShuffleTestConfig
      │   └── PoolAndRedistributeTestConfig
      └── MonteCarloTestConfig
          ├── UniformGuessTestConfig
          └── FixedProbabilityGuessTestConfig

Supporting types:
  PermutationBootstrapMeanConfig
```

Weights are not configured here. They are declared in the semantics of the
ratings (categories of kind `ordered` with a `weighting`, or kind `weighted`
with a matrix), and the analyzer reads them from there; whether a
coefficient accepts them is the analyzer's decision.

## AnalyzerConfig

Fields every analyzer shares:

- `n_resamples` (int, default 1000): bootstrap draws
- `alpha` (float, default 0.05): 0.05 gives a 95% interval
- `random_state` (int, default 42): seed; None is refused, so every run can be
  reproduced
- `ci_method` (str, default "percentile"): "percentile", "bca", or
  "parametric_null"
- `convergence_test_config` (ConvergenceTestConfig | None, default None;
  `convergence_test` in YAML also works): not supported yet, so anything but
  `null` is refused. `ConvergenceTestConfig` (in
  `convergence_test_config.py`) is a stub with no fields
- `hypothesis_test_config` (HypothesisTestConfig | None, default None): the
  hypothesis test, built for the config's coefficient (`COEFFICIENT_NAME`),
  so only a coefficient's config takes one. See below
- `injection` (tuple[InjectorConfig, ...] | None, default None): injection
  steps applied to the ratings before analysis; a single config or a list is
  normalized to a tuple

## GroupCoefficientConfig

Coefficients that read a counts matrix. Adds:

- `balanced_data_only` (bool, default False): require the same number of
  raters on every subject
- `rater_jackknife` (bool, default False): leave-one-rater-out; not supported
  yet, so `true` is refused. Use `SubsetPermutationAnalysis` with
  `subset_k: n_raters - 1` meanwhile

Both must be a real `bool` (`balanced_data_only=1` is refused).

## IndividualMarginalConfig

Coefficients that keep rater identity. Adds `rater_jackknife` (default
False; `true` is refused).

## Leaf configs: parametric null and balance

Only coefficients with a published null variance accept `parametric_null`,
as `ci_method` or as the hypothesis test's method. The others refuse it when
the config is built.

| Config | Weights | parametric_null | balanced_data_only |
|---|---|---|---|
| FleissKappaConfig | yes | yes (Fleiss, Nee & Landis 1979, Eq. 12) | default **True** |
| ScottPiConfig | no | yes (= Fleiss at n = 2) | default False |
| GwetAC1Config | yes (AC2) | no | default False |
| BrennanPredigerConfig | yes | no | default False |
| KrippendorffAlphaConfig | yes | no | default False |
| CohenKappaConfig | yes | yes (Fleiss, Cohen & Everitt 1969) | **True**; `false` refused |
| CongerKappaConfig | no | no | **True**; `false` refused |
| LightKappaConfig | no | no | **True**; `false` refused |

Cohen is always computed on the subjects both raters rated, and Conger and
Light need complete data, so `balanced_data_only: false` does not apply to
them and is refused with a message saying why.

## Permutation configs

`PermutationConfig` wraps a nested coefficient config to compute that
coefficient over rater combinations. Fields:

- `coefficient_to_compute` (str): e.g. "cohen_kappa", "fleiss_kappa"
- `config_of_coefficient` (AnalyzerConfig): the nested config
- `subset_k` (int | list[int] | str | None, default None): subset size(s), for
  subset permutation
- `bootstrap_mean_config` (PermutationBootstrapMeanConfig | None, default
  None): bootstrap of the mean
- `balanced_data_only` (bool, default False): `true` refuses an unbalanced
  panel before anything runs
- `keep_draws` (bool, default True): keep each pair's or subset's draws;
  `false` discards them after use, with the same values and intervals
- `max_evaluations` (int, default `GUARD_MAX_EVALUATIONS`, 2,000,000): the
  most coefficient evaluations a run may make; a larger run is refused before
  it starts

`ci_method: parametric_null` in `config_of_coefficient` is refused:
combinations sharing a rater are correlated, so no closed-form variance
describes them.

- **PairwisePermutationConfig**: `subset_k` must be None. The coefficient
  must be one of `PAIRWISE_PERMUTATION_COEFFICIENTS`, with a matching config.
- **SubsetPermutationConfig**: `subset_k` is required: an int >= 2, a
  non-empty list of distinct ints >= 2, or "all". The coefficient must be
  one of `SUBSET_PERMUTATION_COEFFICIENTS` (Scott's pi is not), with a
  matching config.

Both check that the independent mean has at least 2 draws per combination
and `ci_method: percentile`.

## Supporting types

### Hypothesis test configs (`hypothesis_test_configs/`)

`tester_method` picks the leaf, as `coefficient_to_compute` picks a
coefficient's config, and the choice of test is the choice of H₀:

| tester_method | H₀ | The coefficient is 0 under H₀ for |
| --- | --- | --- |
| `within_rater_shuffle` (default) | raters rate independently, each at their own rates | Cohen, Conger, Light |
| `pool_and_redistribute` | raters rate independently, at shared rates | Fleiss, Scott, Krippendorff, Cohen, Conger, Light |
| `uniform_guess` | raters guess uniformly | every coefficient |
| `fixed_probability_guess` | raters guess with the probabilities given | all but AC1 and Brennan-Prediger |
| `parametric_null` | coefficient = 0, published null variance (for Fleiss and Scott it can reject slightly more often than alpha with few subjects; see `hypothesis_testers/README.md`) | Fleiss, Scott, Cohen only |
| `bootstrap_wald` | coefficient = 0, SE from the analyzer's bootstrap | every coefficient |

`within_rater_shuffle` needs each column to be one rater. If the columns are
slots instead (counts per subject spread over columns, or different raters
for different subjects in the same column), use `pool_and_redistribute`.

Every leaf takes `alternative` ("greater" by default, "two-sided" or
"less") and `alpha` (0.05). The leaves that draw their null take
`n_resamples` (5000) and `random_state` (42); `fixed_probability_guess`
also needs `probabilities`, a mapping of each category to its
probability. `parametric_null` and `bootstrap_wald` refuse `n_resamples`
and `random_state` with the reason. A leaf refuses a coefficient it does not
support (`SUPPORTED_COEFFICIENTS`), naming the testers that do. The old
`method` and `scheme` keys are refused, with a message naming
`tester_method`.

### PermutationBootstrapMeanConfig

- `method` (str): "correlated" (resample subjects, recompute every
  combination) or "independent" (one value from each combination's draws)

Its only setting. The draw count, interval method, level and seed are those
in `config_of_coefficient`. Any other key is refused.

## Using configurations

```python
config = FleissKappaConfig.build_from_yaml("fleiss_config.yaml")
config = FleissKappaConfig.build_from_dict({"n_resamples": 2000, "alpha": 0.05})
config = FleissKappaConfig(n_resamples=2000, alpha=0.05)
```

YAML:

```yaml
n_resamples: 2000
alpha: 0.05
random_state: 42
ci_method: percentile
balanced_data_only: true
hypothesis_test:                     # alias for hypothesis_test_config
  tester_method: within_rater_shuffle
  alternative: greater
  n_resamples: 5000
```

`build_from_dict` resolves key aliases and turns nested dicts into config
objects. Unknown keys are refused, with the nearest match and the valid keys
listed, from a dict or YAML alike and at every level (a nested
`config_of_coefficient` or `hypothesis_test` too).

`summary()` is a record of what was decided, for an audit trail. It is not
an input: it carries `_package_version`, which `build_from_dict` refuses as
an unknown key.

```python
FleissKappaConfig().summary()
# {'n_resamples': 1000, 'alpha': 0.05, 'random_state': 42,
#  'ci_method': 'percentile', '_package_version': '...',
#  'balanced_data_only': True, 'rater_jackknife': False}
```

## Design notes

- **Frozen dataclasses.** A config cannot change after validation.
  `__post_init__` uses `object.__setattr__` only to normalize `injection` to
  a tuple.
- **`_ERROR_PREFIX`** in every module (e.g. `"[CohenKappaConfig] Error"`)
  starts every error message.
- **TypeError vs ValueError.** Wrong type raises TypeError; a wrong value of
  the right type raises ValueError. An unknown key is a ValueError.
- **Warnings.** The only warning is for `parametric_null`, raised with
  `warnings.warn(..., UserWarning, stacklevel=4)` so it can be caught or
  silenced.

## Weighted forms

Krippendorff's papers name versions of alpha by scale: nominal, interval,
ratio, ordinal. Here they are chosen through the semantics instead. Interval
alpha is alpha with `kind: ordered, weighting: quadratic` (for equally
spaced categories); nominal alpha is alpha with `kind: unordered`. Ratio and
ordinal distances can be given as a `weighted` matrix.

Gwet's AC2 is AC1 with weights from the semantics, as for Fleiss' kappa.
Its chance term is from Gwet (2021), Chapter 4; see
`agreement_functions/README.md`.
