# Intermediates

The data structures that sit between validated input (`Ratings`) and final
output (reports, visualizations). Every analysis hands some of them back,
as results to read or to pass to a visualizer. They are rarely built by
users.

The ones an analysis hands back (the result classes, their intervals and
tests, the profiles and `NotComputed`) are exported at the top level, so an `isinstance` check or a
type hint reads `from interrater import BootstrapCIResult`, not
`from interrater.intermediates.results.ci_results import ...`.

## Sub-packages

| Sub-package        | What It Holds                                           | README                        |
|--------------------|---------------------------------------------------------|-------------------------------|
| `estimator_parts/` | Weights, NijMatrix, EstimatorInput. Bare arrays and integers for the computations repeated on every bootstrap draw | [estimator_parts/README.md](estimator_parts/README.md) |
| `data_profiles/`   | BalanceProfile, RaterProfile, RaterSharedMatrix, AgreementProfile, PrevalenceBiasIndex. What the data looks like, beside the coefficient | [data_profiles/README.md](data_profiles/README.md)     |
| `results/`         | Point estimates, CIs, permutation results, hypothesis tests. Everything an analysis produces | [results/README.md](results/README.md) |

## Modules

| Module             | What It Does                                            |
|--------------------|---------------------------------------------------------|
| `not_computed.py`  | `NotComputed(reason=...)`: stands in for a value that does not apply here, with the reason. Keeps three states apart: a number (computed), NaN (computed but undefined for this data), and NotComputed (not applicable). It has no truth value; check `isinstance`. Exported as `interrater.NotComputed`. |

Confidence intervals are computed in `analyzers/ci_methods.py`, not here.
The result objects that carry an interval live in `results/`; the arithmetic
that produces one belongs with the analyzers that call it.

## Data flow

```
Ratings (validated input)          Weights (from the semantics)
    │                                  │
    ├──► EstimatorInput ◄──────────────┘
    │         │
    │         ├──► NijMatrix (group coefficients)
    │         ▼
    │    estimator ──► point_estimate ────────────┐
    │         │                                   │
    │    resampling ──► analyzers/ci_methods ──► CIResult
    │                                             ▼
    ├──► BalanceProfile, RaterProfile,      PointEstimateResult
    │    AgreementProfile ───────────────────────► (carries all of them)
    │
    └──► analyzer.hypothesis_test() ──► HypothesisTestResult (separate)
```

## Dependencies

- `array_utils` (category_counts, n_per_subject, n_per_rater,
  pairwise_overlap)
- `contracts` (EMPTY, MIN_RATERS, MIN_OVERLAP_HARD, MAX_ROWS_PRINTED)
- `semantics`, imported inside `Weights.build_from_categories`
- `data_objects` (`Ratings`), for type hints only
- `numpy`
- `pandas`, imported inside the DataFrame conversions (`NijMatrix`,
  the permutation results)
