# Results

Everything an analysis produces. Each result is a frozen dataclass holding
what is needed to interpret, serialize and plot an outcome without going back
to the raw data.

## Layout

| Path                    | What It Holds                                                      | README                                                       |
|-------------------------|--------------------------------------------------------------------|--------------------------------------------------------------|
| `panel_result.py`       | `PanelResult`, the root ABC both result trees descend from          | below                                                        |
| `analyzer_results/`     | One coefficient, one estimate: the `PointEstimateResult` family     | [analyzer_results/README.md](analyzer_results/README.md)     |
| `permutation_results/`  | One coefficient recomputed over rater subsets: the `PermutationResult` family | [permutation_results/README.md](permutation_results/README.md) |
| `ci_results/`           | The intervals: the `CIResult` family                                | [ci_results/README.md](ci_results/README.md)                 |
| `agreement_parts.py`    | `AgreementParts`, the two terms a coefficient is built from        | below                                                        |
| `hypothesis_test_results/` | The hypothesis tests: the `HypothesisTestResult` family, one leaf per tester | below                                                        |

```
PanelResult (ABC)               panel_result.py
├── PointEstimateResult         analyzer_results/
└── PermutationResult           permutation_results/

CIResult (ABC)                  ci_results/
├── BootstrapCIResult
└── ParametricCIResult

HypothesisTestResult (ABC)      hypothesis_test_results/, on neither tree
├── NormalTheoryTestResult      parametric null, bootstrap Wald
└── SimulatedNullTestResult     permutation, Monte Carlo
```

`PanelResult` is at this level because it belongs to neither subfolder
alone. Each subfolder owns its own base (`PointEstimateResult`,
`PermutationResult`, `CIResult`) and documents its own children.

`CIResult` is a separate tree. It holds an interval and the context
needed to interpret it.

## The classes at this level

| Class                  | What It Holds                                                    | Why It Exists                                                      |
|------------------------|------------------------------------------------------------------|---------------------------------------------------------------------|
| `PanelResult`       | ABC with `summary() -> dict`; the profiles, ci_method, weighting and seed, checked once | Every result can describe itself in plain types.                    |
| `AgreementParts`       | observed, chance, kind ('agreement' for Po/Pe, 'disagreement' for Do/De), weighted | Rebuilds the coefficient; a result can check its point_estimate against them. |

## Hypothesis test results (`hypothesis_test_results/`)

One leaf per tester, in the same tree as the testers and their configs.
The base holds what every test has: `null_hypothesis` (the H₀ line the
tester wrote), the coefficient and its weighting, the point estimate,
`alternative`, `alpha`, `p_value` and `reject_null`. `TESTER_METHOD` is a
class attribute of each leaf, so the class says which test ran.

- **`NormalTheoryTestResult`** (parametric null, bootstrap Wald) adds
  `z_statistic`, `standard_error` and `null_mean`, and is refused unless z
  and p follow from them. The parametric null records its variance's
  reference; the bootstrap Wald test records the interval's draw counts
  (requested and usable) and seed.
- **`SimulatedNullTestResult`** (permutation, Monte Carlo) adds the
  `null_distribution`, `n_resamples` (requested), `n_usable`,
  `n_at_or_above`, `n_at_or_below` and `random_state`, and is refused
  unless the counts fit the draws and p follows from them. Each tail is
  (count + 1)/(n_usable + 1), counting the observed data as one draw, so p
  is never 0 (Phipson & Smyth 2010); two-sided is twice the smaller tail,
  capped at 1. `fixed_probability_guess` also records its probabilities.

`null_reference()` gives what the observed value is compared against: the
draws, or the normal under H₀. `HypothesisTestPlotter` draws either.

The family is standalone. It does not descend from `PanelResult`, but
follows its rules: every field is passed by name, the weighting is checked
by `Weights.check_weights`, and a NaN observed coefficient is refused.

## Across the trees

- **Frozen dataclasses.** A result describes one dataset at one moment and
  does not change after construction.
- **Error prefixes.** Each class has its own `_ERROR_PREFIX`. A child's
  `__post_init__` wraps `super().__post_init__()`, so the child's prefix
  appears even when the parent's check fails.
- **Self-describing.** What is needed to read the number travels with it:
  `ci_method`, `weights_type` and `weight_matrix`, `random_state`,
  `is_exact` (Fleiss, Scott, Gwet, Brennan-Prediger, Krippendorff), the
  balance and rater profiles. A caller never has to ask the config.
- **Imports.** Some callers import from the module file rather than from
  these `__init__`s, so moving a file means updating those imports.

## Dependencies

- `data_profiles` (BalanceProfile, RaterProfile, AgreementProfile)
- `estimator_parts` (`Weights`)
- `not_computed` (`NotComputed`)
- `contracts` (MAX_ROWS_PRINTED)
- `numpy`
- `pandas`, imported inside the permutation results' `to_frame()`
