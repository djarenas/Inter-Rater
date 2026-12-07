# Data Objects

`Ratings` holds validated ratings data. Its constructor raises rather than
repairs, so a `Ratings` that exists has passed every check below.

`Ratings` guarantees valid values, a shape that matches the semantics, no
idle raters, and every subject rated at least twice. It accepts any rating
layout, balanced or not. Whether the data is balanced is asked of it
(`check_my_balance()`) or of the panel's `BalanceProfile`, which is what
`balanced_data_only` checks.

## What Ratings Holds

Three things:

- **category_index**: `(n_subjects, n_raters)` int8 array. Each cell is
  a position in `semantics.categories.names`, or `EMPTY` (-1). Read-only
  after construction.
- **subject_ids**: `(n_subjects,)` object array. One label per row,
  generated as `subject0, subject1, ...` when the data had none.
- **semantics**: a `RatingsSemantics` declaring who the raters are, what
  the categories mean, and what the data was expected to look like.

Ratings stores nothing computed from its data. Whether every subject was
rated the same number of times, or the counts per category, are computed
when asked (`check_my_balance()`, `to_nij_matrix()`). This keeps it cheap
to build; the permutation analysis builds one for every pair or subset.

## Validation

All validation lives in `_ratings_validation.py`, separate from the
class. Every error starts with `[Ratings] Error`.

The checks, in the order they run:
1. dtype (must be integer, not float; NaN means EMPTY was not used)
2. shape (2-D, at least MIN_SUBJECTS rows)
3. values in range for the declared categories, before the cast to int8,
   which would wrap 256 to 0
4. rater count matches semantics
5. subject count matches semantics (if declared)
6. subject ids match row count
7. subject ids unique (unless semantics say otherwise)
8. no idle raters (every declared rater rated at least one subject)
9. every subject rated at least twice (MIN_RATINGS_PER_SUBJECT non-EMPTY cells per row)

## Dependencies

- `semantics` (RatingsSemantics)
- `contracts.py` (EMPTY, INDEX_DTYPE, LABEL_DTYPE, MIN_SUBJECTS,
  MIN_RATINGS_PER_SUBJECT)
- `array_utils.py` (balance, crossing and category counts)
- `intermediates` (NijMatrix, imported inside `to_nij_matrix()`)
