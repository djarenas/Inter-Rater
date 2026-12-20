# Data Profiles

Structural metadata about the ratings. Profiles describe the shape of the
data (i.e. how subjects and raters are distributed). This helps downstream
code (reports, visualization, interpretation) to adapt without
re-inspecting the raw arrays.

| Class               | What It Holds                                              | Why It Exists                                                                 |
|---------------------|------------------------------------------------------------|-------------------------------------------------------------------------------|
| `AgreementProfile`  | Category prevalence, category-specific agreement, per-rater marginals, and the prevalence/bias indices, on the subjects rated at least twice | A coefficient is one number; this is what a reader needs to understand it. |
| `BalanceProfile`    | Whether ratings are balanced, and how many ratings each subject got | Reports and visualizations need to know data shape, not just coefficient values. |
| `RaterProfile`      | The raters: names, how many subjects each rated, and their overlap (a `RaterSharedMatrix`) | Who rated what. Needs rater identity, so it exists only for data built from ratings. |
| `RaterSharedMatrix` | (n_raters, n_raters) symmetric matrix of shared subject counts | Overlap diagnostics: which rater pairs share enough subjects for a stable estimate. |
| `PrevalenceBiasIndex` | Two raters, two categories: the four cells, the prevalence index and the bias index, with the positive category and rater order | Shows how prevalence and bias move kappa at the same observed agreement: a dominant category lowers it, one rater saying "positive" more often raises it (Byrt, Bishop & Carlin 1993). |

## AgreementProfile

- `prevalence` -- the package's p_j, averaged per subject: the same numbers
  Fleiss', Scott's and Gwet's chance terms use, so the profile explains the
  coefficient rather than describing different data.
- `specific_agreement` -- for each category, of the ratings in it, the
  share the other rater of a pair matched. Unweighted. On balanced data,
  Po = Sum_j p_j * s_j; on unbalanced data that identity does not hold,
  because Po averages per subject and this pools pairs.
- `rater_marginals` -- each rater's shares, as Cohen's and Conger's chance
  terms use them.
- `prevalence_bias` -- a `PrevalenceBiasIndex` for two raters and two
  categories, otherwise `NotComputed` with the reason.

Computed on the subjects rated at least twice.

It prints two labelled tables: how often each category was used (an
"overall" row, then one row per rater under it), and how often raters agreed
on each category. On unbalanced data the overall row is the per-subject
average the coefficients use, so it is not exactly the mean of the rater
rows.

Built with `build_from_ratings()`. Plotted by `AgreementProfilePlotter` (see
`visualizers/README.md`): `draw_rater_marginals()` and
`draw_specific_agreement()`.

## BalanceProfile

The subject side only. Its one field is `n_per_subject`; `is_balanced`,
`subject_counts` ({raters: subjects}), `raters_per_subject` (when
balanced), `n_subjects` and `max_raters_per_subject` are properties worked
out from it, so they cannot disagree. Every result carries one. Built with
`build_from_ratings()`.

Plotted by `BalanceProfilePlotter` (see `visualizers/README.md`).

## RaterProfile

The rater side: `rater_names`, `n_subjects`, `n_per_rater` and
`rater_overlap` (a `RaterSharedMatrix`), with `n_raters` and `fill_rate`
derived from them so they cannot disagree. It checks that the overlap's
diagonal is each rater's own total.

Built with `build_from_ratings()`. Every result carries one.

The printed tables, `to_frame()`, summaries and plots name raters through
`rater_profile.rater_names`. Plotted by `RaterProfilePlotter` (see
`visualizers/README.md`): `draw_overlap()` and `draw_counts()`.

## PrevalenceBiasIndex

Byrt, Bishop and Carlin (1993), for two raters and two categories. The
definitions and signs are theirs (pp. 424–425):

- prevalence index = (a - d) / N: above zero, more agreement on the positive
  category than on the negative one;
- bias index = (b - c) / N = P(rater_b says positive) - P(rater_a says
  positive): above zero, rater_b says positive more often.

"Positive" is the first declared category. Both the category and the rater
order travel with the numbers and are printed in words, because the signs
mean nothing without them. The four cells are stored and the indices worked
out from them, so they cannot disagree.

Built with **`build_from_pair()`**: two raters' answers on the subjects both
rated. Both indices are computed.

For two categories, PABAK (prevalence- and bias-adjusted kappa) equals
2 Po - 1, which is unweighted Brennan-Prediger, so it has no field of its own.

## RaterSharedMatrix

Entry (i, j) is how many subjects raters i and j both rated. Diagonal
is each rater's total. Built with `build_from_ratings()`; a `RaterProfile`
holds one as `rater_overlap`. Provides `thinnest_pair`, `below(threshold)`,
and `render()` for diagnostics.

## Dependencies

- `array_utils`: `n_per_subject` (balance_profile), `n_per_rater`
  (rater_profile), `pairwise_overlap` (rater_shared_matrix)
- `contracts`: `EMPTY` (agreement_profile, prevalence_bias_index),
  `MIN_OVERLAP_HARD` (rater_shared_matrix)
- `not_computed`: `NotComputed` (agreement_profile)
- numpy

## References

- Byrt, T., Bishop, J., & Carlin, J. B. (1993). Bias, prevalence and kappa.
  *Journal of Clinical Epidemiology*, 46(5), 423–429.
