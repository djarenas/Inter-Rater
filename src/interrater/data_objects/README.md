# Data Objects

The validated arrays that hold ratings data. If a data object exists, it
is complete and requires no further validation downstream. The constructor
raises errors instead of repairing.

## The Hierarchy

| Class             | Guarantee                                        | What It Buys You                       |
|-------------------|--------------------------------------------------|----------------------------------------|
| `Ratings`         | Valid values, shape matches semantics, no idle raters, every subject rated at least twice | Accepts any rating layout              |

## What Ratings Holds

Three things, and nothing else:

- **category_index**: `(n_subjects, n_raters)` int8 array. Each cell is
  a position in `semantics.categories.names`, or `EMPTY` (-1). Read-only
  after construction.
- **subject_ids**: `(n_subjects,)` object array. One label per row,
  generated as `subject0, subject1, ...` when the data had none.
- **semantics**: a `RatingsSemantics` declaring who the raters are, what
  the categories mean, and what the data was expected to look like.

Ratings stores nothing about itself. How skewed the categories are,
whether every subject was rated the same number of times, are
facts computed when asked (`check_my_balance()`,
`to_nij_matrix()`). Keeping them as methods keeps Ratings cheap to build,
which matters because the permutation analysis builds one for every pair or
subset.

## Validation

All validation lives in `_ratings_validation.py`, separate from the
classes. Each check takes the concrete class name so that a subclass of
`Ratings` failing a base check says its own name, not `Ratings`.

The validation chain, in the order it runs:
1. dtype (must be integer, not float; NaN means EMPTY was not used)
2. shape (2-D, at least MIN_SUBJECTS rows)
3. values in range for the declared categories, before the cast to int8,
   which would wrap 256 to 0 (and checked again after it)
4. rater count matches semantics
5. subject count matches semantics (if declared)
6. subject ids match row count
7. subject ids unique (unless semantics say otherwise)
8. no idle raters (every declared rater rated at least one subject)
9. every subject rated at least twice (MIN_RATINGS_PER_SUBJECT non-EMPTY cells per row)

## Dependencies

- `semantics` (Categories, RatingsSemantics)
- `contracts.py` (EMPTY, INDEX_DTYPE, LABEL_DTYPE, MIN_SUBJECTS,
  MIN_RATINGS_PER_SUBJECT)
- `array_utils.py` (balance and crossing checks, category counts)
- `intermediates` (NijMatrix, imported inside `to_nij_matrix()`)
