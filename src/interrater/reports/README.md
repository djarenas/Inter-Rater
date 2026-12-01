# Reports

What a run of the package did, written for a person to read. Reports are
meant to be terminal: nothing downstream should consume one. 
They are a presentation layer, a sibling of `visualizers` in the medium of prose.

Every report holds everything it computed and offers two views of it:
`summary()` in plain types for writing to disk, and `render(verbosity)` as
text. Both read the same fields. `_wording.py`
holds `counted(n, "rater")`, which spells "1 rater" and "1,617 rows".

## Report classes

| Class             | What it records                                          |
|-------------------|----------------------------------------------------------|
| `MatchingReport`  | What happened to the strings: nulls, missing markers, repairs, unknowns. Per rater and per subject. |
| `DropReport`      | What was removed for thinness: which raters, which subjects, and in how many passes. |
| `DropPass`        | One sweep of the drop loop -- how many raters and subjects fell in that pass. |
| `CategoryReport`  | Which declared categories were used, which were unused, which are rare (used but too seldom to estimate). |
| `CleaningReport`  | The composite: all three sub-reports, plus the declared and effective semantics, shapes in and out, and the config that produced it. |

## CleaningReport

The top-level receipt. It holds:

- **declared_semantics** -- the rating task as written, before any row was read.
- **effective_semantics** -- the rating task the surviving data actually
  describes. The declared one unless something was dropped: a rater or a
  category changes the task (`semantics_changed`); a subject only clears a
  declared `n_subjects`, which was an expectation about the file.
- **config** -- the `CleanerConfig` that was applied (imported under
  `TYPE_CHECKING` to avoid a circular dependency with `cleaners/`).
- **matching, drops, categories** -- the three sub-reports.

Key properties: `semantics_changed`, `k_changed`, `survived`,
`n_subjects_lost`, `n_raters_lost`.

`summary()` returns the full record in plain types, including the cleaner
config that produced it (`cleaner_config`, in the shape
`CleanerConfig.build_from_dict` reads) and the package version
(`_package_version`). `to_yaml(path)` writes it to disk, so the record alone
says how the data was cleaned and by which release.

`render(verbosity)` validates verbosity (`"summary"` or `"full"`) and
delegates to each sub-report's `render()`. When semantics changed, an
extra section names what moved and why it matters for the arithmetic.

## A worked example

`example_data/Synthetic_with_drops` is a made-up screening of 30 abstracts
by 8 reviewers, built so that raters and subjects are dropped over three
passes (its README section walks through them). Cleaned with its own
config, `print(cleaner.report)` gives:

```
CleaningReport
    in         : 30 rows x 9 columns
    out        : 25 subjects x 5 raters (83.3% of rows kept)

Matching
    cells      : 240
    no rating  : 143 (59.6%): 0 arrived null, 143 matched a missing marker
    matched    : '-' 143

Drops
    rule       : at least 2 ratings per rater and 2 per subject (settled after 4 passes)
    raters     : 3 removed
                 eve (1 rating), fay (1 rating), gil (1 rating)
    subjects   : 5 removed
                 1 subject holding 0 ratings, 4 subjects holding 1 rating

Categories (cleaned data: 90 ratings)
    share      : include 22%, exclude 60%, maybe 18%

Semantics
    declared   : 8 raters ['ann', 'bob', 'cat', 'dan', 'eli', 'eve', 'fay', 'gil'], K=3
    effective  : 5 raters ['ann', 'bob', 'cat', 'dan', 'eli'], K=3
    raters     : eve (1 rating), fay (1 rating), gil (1 rating) fell below min_ratings_per_rater and were dropped

    Your Ratings carries the effective declaration, not the one you wrote.
    The effective declaration is in summary() in the shape a semantics
    YAML takes, if you want to adopt it.
```

- "9 columns" counts the `subject_id` column with the 8 raters.
- "settled after 4 passes": three passes dropped something and the fourth
  dropped nothing, which is how the cleaner knows to stop.
- fay and gil show 1 rating, not the 2 each had in the file: the report
  gives the count each rater was judged on in the pass that removed them.
- The Semantics section appears because raters were dropped, which changes
  the rating task the Ratings describes.

## Dependencies

- `semantics` -- `RatingsSemantics`, `DistanceCategories` (for the
  weight-shift warning when K changes on an ordinal scale)
- `cleaners` -- `CleanerConfig` (annotation only, under `TYPE_CHECKING`)

## Future

- As of 2.1.0, a coefficient's result is read from its own printed form
  (`print(result)`). Reports may take over some of that in a later version.
