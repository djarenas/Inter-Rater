# Resampling Functions

Bootstrap, jackknife, and permutation resampling for confidence intervals, null hypothesis testing, and diagnostics.

## Why resampling

Every coefficient in the interrater package gets its bootstrap interval by
resampling the subjects, recomputing the coefficient on each draw, and
calculating the interval from the draws.

- **One procedure for every coefficient.** Fleiss, Scott, AC1,
  Brennan-Prediger, Krippendorff, Cohen, Conger and Light all use the same
  subject bootstrap. No coefficient needs a variance formula of its own.
- **An interval around the estimate.** The bootstrap describes how the
  coefficient varies around the value observed. The published large-sample
  variance for Fleiss' kappa (Fleiss, Nee & Landis 1979) is derived under the
  hypothesis of no agreement beyond chance, which suits a test of zero rather
  than an interval around a non-zero kappa.
- **Few assumptions.** Subjects must be independent and drawn from the same
  population. The ratings need not be multinomial, and the panel need not be
  balanced.

The cost is computation: a thousand draws means a thousand coefficients.

## The rule that governs every function here

**An empty cell is part of the design.** A cell is empty because that rater
was not shown that subject. Every function here keeps those cells empty:
nothing is drawn into them, shuffled into them, or left out because of them.

Five subjects and three raters (· = not rated):

```
            A   B   C
  subj 1    0   1   ·
  subj 2    1   1   1
  subj 3    ·   0   0
  subj 4    1   ·   0
  subj 5    0   0   ·
```

What that means for each function:

- **The bootstrap and jackknife use only the subjects the coefficient used.**
  Cohen's kappa for A and C uses subjects 2 and 4, the only ones both rated.
  Its bootstrap draws from those two, and its jackknife leaves out one of
  those two. Leaving out subject 1 would change nothing, because subject 1
  was never part of the A-C comparison, and BCa would read that zero change
  as information.
- **`within_rater_shuffle` moves each rater's answers only among the subjects
  that rater rated.** A's four answers are shuffled among subjects 1, 2, 4
  and 5; subject 3 stays empty for A:

  ```
            A before   A after
  subj 1       0          1
  subj 2       1          0
  subj 3       ·          ·      stays empty
  subj 4       1          0
  subj 5       0          1
  ```

- **`within_subject_shuffle` moves each subject's answers only among the
  raters who rated it.** Subject 1's answers can swap between A and B; C
  stays empty.
- **`pool_and_redistribute` deals the pooled answers back only into the
  eleven rated cells.**

In general, the subjects a coefficient uses are the ones rated by at least two
of its raters: both raters for a pair, at least two of k for a subset. A
subject with one rating has nothing to agree or disagree with.

The functions here do not check this; the callers do. `Ratings` refuses
subjects rated once, and subset permutation restricts each subset to its pool
before resampling.

## The seven functions

### Subject-Level Resampling

#### `subject_bootstrap(data, n_resamples=1000, random_state=42)`

Resample *subjects* with replacement. Takes an `EstimatorInput` and yields n_resamples of them, each drawn with replacement from the original subject rows. Each keeps K and the weights, so a draw that misses a rare category is still computed against the rating task's K.

**Supports:** All coefficients (group and pairwise). Pairs and subsets of
raters are taken with `EstimatorInput.select_raters()` before resampling,
not by a function here.

**Use for:** Confidence intervals around point estimates.

**Why this works:** Subjects are the unit of independence. Resampling them preserves the correlation structure between raters across subjects.

#### `subject_jackknife(data)`

Leave-one-subject-out. Takes an `EstimatorInput` and yields n_subjects of them, each with one subject removed, K and weights kept.

**Supports:** All coefficients.

**Use for:** BCa acceleration, first and foremost. Also bias diagnostics and stability analysis -- how much does the estimate change when we drop each subject?

**Why BCa needs it:** acceleration is the standardized skewness of these leave-one-out values (Efron & Tibshirani 1986, eq. 8.5). It measures how fast the coefficient's standard error changes as the coefficient itself changes, which is a property of the data and cannot be recovered from a bootstrap distribution -- that describes the spread at one value only.

### Permutation Resampling

These generate null distributions by shuffling without replacement. Conceptually different from bootstrap: they destroy chosen structure rather than resample it.

All three keep the missing-data structure exactly: they move only answers that were given, and put them back only into cells that were rated. No answer lands on a subject its rater was not shown, every rater keeps their workload, and every subject keeps its number of ratings. Which cells are empty is the design of the study; a generic routine that fills the gaps, or drops incomplete rows, tests a different study from yours, and nothing in its output says so.

`within_rater_shuffle` and `pool_and_redistribute` draw the nulls of the testers of the same names (`tester_method`): raters who rate independently, each at their own rates or at shared rates. `within_subject_shuffle` is not a tester: it keeps the agreement, so it cannot test independence.

#### `within_rater_shuffle(category_index, n_resamples=5000, random_state=42)`

Shuffle each rater's answers across the subjects that rater rated, independently for each rater. Preserves each rater's marginal distribution (how often they use each category) but breaks the subject-rater pairing.

**Null hypothesis:** "Raters agree no more than expected given their individual category-usage biases."

**Use for:** The strongest permutation test that respects rater-level marginals.

#### `within_subject_shuffle(category_index, n_resamples=5000, random_state=42)`

Shuffle category assignments within each subject's row. Preserves per-subject category counts but breaks the association between rater identity and category choice.

**Null hypothesis:** "The pattern of which rater chose which category within a subject is random."

**Note:** This shuffle keeps each subject's set of answers, and with it the agreement, so it cannot test H₀: coefficient = 0. For group coefficients that discard rater identity (Fleiss, Scott, AC1, Brennan-Prediger, Krippendorff) the coefficient does not change at all; for Cohen, Conger and Light the null distribution sits near the pooled coefficient (Scott, Fleiss). It was removed as a hypothesis test scheme in 2.1.0. Its null is about the raters: it suits statistics the shuffle can move, such as the spread of coefficients across rater pairs or subsets, or the gap between an individual-marginal and a pooled coefficient (Cohen − Scott).

#### `pool_and_redistribute(category_index, n_resamples=5000, random_state=42)`

Pool all non-missing ratings and redistribute them randomly into the cells that were rated, preserving only global category proportions.

**Null hypothesis:** "There is no structure in the data beyond the overall category proportions."

**Use for:** The strongest null -- breaks both subject-rater pairing and rater-level marginals.

### Monte Carlo Resampling

These draw new answers from a model rather than reuse the observed ones. Each draw puts a new category in every rated cell and leaves empty cells empty, so the missing-data structure is kept as in the shuffles.

#### `uniform_guess(category_index, n_categories, n_resamples=5000, random_state=42)`

Every rated cell gets a category drawn uniformly from the K declared categories.

**Null hypothesis:** "Raters guess uniformly." Every coefficient is 0 under it, Gwet's AC1 and Brennan-Prediger included.

#### `fixed_probability_guess(category_index, probabilities, n_resamples=5000, random_state=42)`

Every rated cell gets a category drawn with the given probabilities (in category order).

**Null hypothesis:** "Raters guess independently with these probabilities." Every coefficient is 0 under it except AC1 and Brennan-Prediger, whose chance terms assume uniform guessing.

## Generator Design (Iterators)

All seven functions return **generators** (Iterators), not lists. Each time you iterate, the function yields one resample.

**Why generators?**

Memory efficiency at scale:

```python
# List approach (stores everything in RAM):
resamples = list(subject_bootstrap(data, n_resamples=10000))  # 10,000 resamples in memory

# Generator approach (one resample at a time):
for resample in subject_bootstrap(data, n_resamples=10000):
    compute_coefficient(resample)  # Process one, discard, get next
```

At 1000+ resamples and large datasets, generators are essential.

**Speed:** Negligible overhead. The coefficient computation (milliseconds) dwarfs the resampling overhead (microseconds).

**Analyzer usage.** An analyzer drives the loop: it draws from the
function, computes its coefficient on each draw, and hands the point, the
draws and the interval from `ci_methods` to its result class. The functions
here never build a result.

## Module Structure

```
resampling_functions/
  __init__.py
  subject_resampling.py       # subject_bootstrap, subject_jackknife
  permutation_resampling.py   # within_rater_shuffle, within_subject_shuffle, pool_and_redistribute
  monte_carlo_resampling.py   # uniform_guess, fixed_probability_guess
  README.md
```

## Adding New Resampling Functions

New resampling functions should:

1. **Return a generator**: `Iterator[np.ndarray]` (permutations) or `Iterator[EstimatorInput]` (subject resampling)
2. **Yield modified data** (same shape or subset shape)
3. **Document what they yield and when to use them**
4. **Add to __all__ in __init__.py**

Example (leave-one-pair-out):

```python
def pairwise_jackknife(category_index: np.ndarray) -> Iterator[np.ndarray]:
    """Leave-one-pair-out across all rater pairs."""
    n_raters = category_index.shape[1]
    
    for i in range(n_raters):
        for j in range(i + 1, n_raters):
            keep = [k for k in range(n_raters) if k not in (i, j)]
            yield category_index[:, keep]
```

Analyzers decide how to use it. No coupling to coefficients or contracts.

## References

- Efron, B. (1979). Bootstrap methods: another look at the jackknife.
  *The Annals of Statistics*, 7(1), 1-26.
- Efron, B., & Tibshirani, R. (1986). Bootstrap methods for standard errors,
  confidence intervals, and other measures of statistical accuracy.
  *Statistical Science*, 1(1), 54-77.
- Efron, B., & Tibshirani, R. J. (1993). *An Introduction to the Bootstrap*.
  Chapman & Hall. Chapter 15: Permutation tests.
- Fleiss, J. L. (1971). Measuring nominal scale agreement among many raters.
  *Psychological Bulletin*, 76(5), 378-382.
- Fleiss, J. L., Nee, J. C. M., & Landis, J. R. (1979). Large sample variance
  of kappa in the case of different sets of raters. *Psychological Bulletin*,
  86(5), 974-977.
