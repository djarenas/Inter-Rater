# Hypothesis testers

One tester per `tester_method`. The choice of tester is the choice of H₀,
and each result states its H₀.

## The tree

```
HypothesisTester (abstract)
├── NormalTheoryTester (abstract)        p from a normal z
│   ├── ParametricNullTester             SE under H₀, published
│   └── WaldTester (abstract)            SE at the estimate
│       └── BootstrapWaldTester          SE = SD of the analyzer's bootstrap
└── SimulatedNullTester (abstract)       p from drawn nulls
    ├── PermutationTester (abstract)     shuffles the observed answers
    │   ├── WithinRaterShuffleTester
    │   └── PoolAndRedistributeTester
    └── MonteCarloTester (abstract)      draws new answers from a model
        ├── UniformGuessTester
        └── FixedProbabilityGuessTester
```

The hypothesis test configs (`configs/hypothesis_test_configs/`) and results
(`intermediates/results/hypothesis_test_results/`) are the same tree, so each
leaf tester has one config and one result with matching names
(`CONFIG_CLASS`, `RESULT_CLASS`), checked when the class is defined.

## How a test runs

The analyzer builds its tester in its constructor
(`HypothesisTester.build(analyzer, config)`), and the tester checks its data
then (`_check_data`). `hypothesis_test()` calls `run()`, the same steps for
every test: the point estimate (NaN refused), the null distribution, the
p-value, the decision, the result.

| Tester | Null distribution | The coefficient is 0 under H₀ for |
| --- | --- | --- |
| `ParametricNullTester` | normal, mean and SD from `analyzer._null_variance()` (see below) | every coefficient it takes (Fleiss, Scott, Cohen) |
| `BootstrapWaldTester` | normal, mean 0, SD of the analyzer's bootstrap draws | every coefficient |
| `WithinRaterShuffleTester` | each rater's answers shuffled across subjects | per-rater chance: Cohen, Conger, Light |
| `PoolAndRedistributeTester` | all answers pooled and dealt back | pooled chance: Fleiss, Scott; Krippendorff; and per-rater chance (shared rates are a case of each rater's own) |
| `UniformGuessTester` | a uniform category in each rated cell | every coefficient |
| `FixedProbabilityGuessTester` | a category with the given probabilities in each rated cell | all but Gwet's AC1 and Brennan-Prediger |

The last column is `ZERO_FOR`: the chance models (`CHANCE_MODEL` of each
coefficient's result) whose coefficient is 0 in the population under that
H₀. The printed H₀ is "H₀: <coefficient> = 0" for those, and otherwise H₀ in
words with the mean of the null, e.g. "H₀: raters rate independently, each
at their own rates (Gwet's AC1 null mean 0.804)". The null mean of the
statistic is not the criterion: under pooled shuffling Fleiss' kappa has
a mean of about -1/(N-1) in finite samples (N the number of ratings), but
its population value is 0.

`WithinRaterShuffleTester` needs each column to be one rater: it keeps each
column's rates. If the columns are slots (counts per subject spread over
columns, or different raters for different subjects in the same column), use
`pool_and_redistribute`.

Every tester keeps the missing-data structure: a draw changes only rated
cells, so every rater keeps their workload and every subject its number of
ratings.

## The parametric null for Fleiss and Scott

The null mean is Fleiss, Nee & Landis's (1979, Eq. 17) bias term,
-1/(N(n-1)), applied as published. It approximates E[chi-square] by N - 1,
which overstates the bias for small N. With that and the normal
approximation, the test rejects more often than alpha at small N: 0.047 to
0.078 (median 0.064) at alpha = 0.05 ("greater"), over 15 to 40 subjects,
2 to 4 raters and 2 or 3 categories. With the null mean -1/(Nn - 1) it is
0.047 to 0.070 (median 0.056), so the bias term is only part of the cause.
The simulation is in `analyses/parametric_null_size/`. The tests that draw
their null do not rely on either.

## Data checks

- `ParametricNullTester`: balanced data, and weights only for a coefficient
  whose null variance has a weighted form (Cohen). The rule is
  `variance_functions.parametric_null_problem`, shared with
  `ci_method: parametric_null`.
- `BootstrapWaldTester`: the analyzer's config must make bootstrap draws
  (not `ci_method: parametric_null`).
- `FixedProbabilityGuessTester`: the probabilities name exactly the
  semantics' categories.

## References

Fleiss, J. L., Cohen, J., & Everitt, B. S. (1969). Large sample standard
    errors of kappa and weighted kappa. *Psychological Bulletin*, 72(5),
    323-327.

Fleiss, J. L., Nee, J. C. M., & Landis, J. R. (1979). Large sample variance
    of kappa in the case of different sets of raters. *Psychological
    Bulletin*, 86(5), 974-977.

Phipson, B., & Smyth, G. K. (2010). Permutation P-values should never be
    zero: calculating exact P-values when permutations are randomly drawn.
    *Statistical Applications in Genetics and Molecular Biology*, 9(1),
    Article 39.
