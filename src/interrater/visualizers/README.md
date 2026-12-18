# Visualizers

Plots of results and of the data behind them.

Every plot draws on an `ax` you pass, or makes a new figure, and returns the
`Figure`. None calls `plt.show()` or saves a file. matplotlib is imported
only when a plot is first used.

## What each plot shows

| Plot | Takes | Shows |
|------|-------|-------|
| `plot_bootstrap_distribution(result)` | a coefficient's result from `estimate()` | The usable bootstrap draws, the point, and the interval labeled with the method that produced it. For BCa, the plain percentile interval as an outline and the two corrections (z0, a) in words. |
| `HypothesisTestPlotter` | any `hypothesis_test()` result, via `build_from_result(result, bins=...)` | `draw()`: the null under H₀ (a histogram of the draws, or the normal curve of a z-test), the observed value, the tail that gives p in red, the null mean, and the p-value with its arithmetic or z. The title is the result's H₀. |
| `plot_pairwise_permutation(result)` | a `PairwisePermutationResult` | Every pair under both of its raters, with per-pair intervals and the mean with its interval. |
| `plot_subset_sorted(result)` | one `SubsetPermutationResult` (`result[k]` from a multi-k run) | Every subset of one size, sorted by value, with intervals and the mean. |
| `plot_subset_strip(result)` | a `MultiKSubsetResult` | Every subset at every size, and how the mean moves with panel size. |
| `RaterProfilePlotter` | `Ratings`, or any result built from ratings | `draw_overlap()`: subjects shared by each pair of raters. `draw_counts()`: subjects each rater rated. |
| `BalanceProfilePlotter` | `Ratings`, or any result | `draw()`: how many subjects got 1, 2, 3, ... raters. |
| `AgreementProfilePlotter` | `Ratings`, or a coefficient's result | `draw_rater_marginals()`: each rater's share in each category. `draw_specific_agreement()`: each category's prevalence and specific agreement. |

In the three permutation plots, a pair, subset or mean whose bootstrap ran
and produced no interval (every draw failed) is drawn hollow, with a legend
entry saying so, rather than without a whisker like one that was never
bootstrapped.

## The profile plotters

The three profile plotters are classes, one per profile. Each holds its
profile and is built by the constructor that fits what you have:

```python
from interrater import (
    AgreementProfilePlotter, BalanceProfilePlotter, RaterProfilePlotter,
)

raters = RaterProfilePlotter.build_from_ratings(ratings)
raters.draw_overlap()      # heatmap of shared subjects
raters.draw_counts()       # bar per rater

BalanceProfilePlotter.build_from_result(result).draw()

agreement = AgreementProfilePlotter.build_from_result(result)
agreement.draw_rater_marginals()      # each rater's share in each category
agreement.draw_specific_agreement()   # prevalence and specific agreement
```

- **`RaterProfilePlotter`** draws the result's rater profile.
  - `draw_overlap()`: the full matrix in declared rater order. The diagonal
    is each rater's own total, white and outside the color scale, so the
    colors compare pairs only. A pair sharing fewer than 2 subjects is
    hatched: the analysis gives it no coefficient. `annotate=False` drops
    the cell numbers on large panels.
  - `draw_counts()`: one bar per rater, in the heatmap's order, with a dashed
    line at all subjects.
- **`BalanceProfilePlotter`** draws the subject side. `draw()` has one bar
  for every count of raters from the fewest to the most, so a count no
  subject had shows as a zero bar, and each bar's count is written on it.
- **`AgreementProfilePlotter`** draws the result's agreement profile. A
  permutation result carries none, so it is built from `Ratings` or a
  coefficient's result.
  - `draw_rater_marginals()`: bars grouped by category, one per rater.
    Raters who use a category at different rates show as bars of different
    heights; for two raters and two categories, the gap on the first
    category is Byrt, Bishop & Carlin's (1993) bias index.
  - `draw_specific_agreement()`: two bars per category, prevalence and
    specific agreement, with each value written on its bar. A category
    nobody used is marked n/a. Prevalence is specific agreement's chance
    level: under Fleiss's (1971, p. 380) null model, a pair involving a
    category agrees on it with probability equal to its prevalence, so each
    specific agreement is read against its prevalence, not against zero.
    With two raters, specific agreement is the proportion of positive and of
    negative agreement, which Byrt, Bishop & Carlin (1993, p. 428) give,
    after Cicchetti and Feinstein, as a way to resolve the paradoxes of high
    agreement with low kappa.

The overlap heatmap is the context a pairwise or subset table needs on
partially crossed data: a pair resting on 8 shared subjects and one resting
on 400 print the same way.

## Functions now, classes later

The four other result plots are functions, as in 2.0. The three profile
plotters are classes because they take several kinds of input (ratings,
counts, results) through named constructors, and `HypothesisTestPlotter`
because it draws every tester's result, choosing the drawing for the
result's branch. Converting the four functions to the same pattern is
planned for a later version.
