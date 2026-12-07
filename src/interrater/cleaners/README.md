# Cleaners

The preferred way to build a `Ratings` for analysis. The cleaner takes a
messy pandas DataFrame and returns a validated `Ratings`, with a
`CleaningReport` of everything that changed.

## Configuration layer

Every decision the cleaner makes is declared before the data is seen.
Three objects hold those decisions, bottom-up:

| Class                    | What it declares                                        |
|--------------------------|---------------------------------------------------------|
| `FrameLayout`            | Whether the frame's column labels must match the declared raters (otherwise raters are taken by position), and which column (if any) holds subject IDs. |
| `InsufficientDataPolicy` | Minimum ratings per rater and per subject for dropping thin data. Sweeps repeat until nothing more falls below them. |
| `CleanerConfig`          | Everything else: case sensitivity, whitespace stripping, missing-value markers, value repairs, policies for unknown responses and unused categories, plus the two delegates above. |

The keys, as written in a cleaner YAML:

| Key | Default | What it sets |
|---|---|---|
| `frame_layout.use_column_names` | `true` | Column labels must equal the declared rater names; `false` takes raters by position |
| `frame_layout.subject_id_col` | `null` | The column holding subject ids; `null` numbers the subjects |
| `case_sensitive` | `false` | Whether matching distinguishes case, for category names, `missing_values` and `value_map` keys alike |
| `strip_whitespace` | `true` | Trim before matching |
| `missing_values` | `['']` | Strings that mean no rating. Nulls are always missing |
| `value_map` | `{}` | Repairs: a string as it appears in the file, mapped to the category it was meant to be |
| `unknown_policy` | `error` | A value that is still not a category: `error` stops the run, `empty` treats it as no rating and counts it |
| `unused_categories` | `error` | A declared category nobody chose: `error`, or `keep` to leave it in K |
| `insufficient_data_drops.min_ratings_per_rater` | 2 | Raters with fewer ratings are dropped |
| `insufficient_data_drops.min_ratings_per_subject` | 2 | Subjects with fewer ratings are dropped |
| `rare_threshold` | 10 | A used category with fewer ratings is marked rare in the cleaning report; changes no data |

`CleanerConfig.to_dict()` writes a config back in this shape.

`CleanerConfig.build_from_dict` and `CleanerConfig.build_from_yaml` build a
config from a plain dictionary or a YAML file, so that the entire cleaning
specification can live in a versioned file alongside the analysis.

## RatingsCleaner

The public entry point. Takes a DataFrame, a `RatingsSemantics`, and a
`CleanerConfig`, and produces two things: a `Ratings` and a
`CleaningReport`.

The pipeline runs in five steps:

1. **Config-vs-semantics check**: repairs pointing at categories that do
   not exist, missing markers that are also valid responses, and category
   names the matching rule cannot tell apart are refused before any cell
   is read.
2. **Reading the frame**: the subject id column is taken out, the rater
   columns are checked against the semantics (by name, or by position),
   `n_subjects` is checked, and decimal columns are refused.
3. **Matching and encoding**: in one pass, each cell is normalised (case
   folding, whitespace stripping), matched against the categories,
   missing markers and repairs, and encoded as its category position or
   `EMPTY`. A value that matches nothing follows `unknown_policy`.
4. **Dropping**: raters and subjects below the minimums are swept out,
   pass after pass until a pass drops nothing.
5. **Unused categories**: a declared category nobody chose follows
   `unused_categories`, and the counts per category go to the report.

All repair is accounted for. Everything that changes is counted,
attributed to the rule that caused it, and broken down per rater.

**Read the file as text.** Ratings are matched as strings, so a rater
column read as decimals is refused in step 2: pandas turns a numeric
column with a blank cell into float64, and `1` arrives as `1.0`. Use
`pd.read_csv(path, dtype=str)`.

## Private modules

| Module            | What it does                                            |
|-------------------|---------------------------------------------------------|
| `_string_utils.py`| `fold`, `fold_collisions`, `describe_folding`, `build_lookup`: string normalisation, finding different strings that fold alike, and lookup-table construction. Free functions over plain strings; the config and the cleaner call the same code so matching is guaranteed consistent. |
| `_drop_utils.py`  | `rating_counts`, `sweep_once`, `sweep_until_settled`, `distribution`: row and column dropping over the code array. Free functions over numpy; the cleaner supplies thresholds, gets back boolean masks. |

## Data flow

```
DataFrame (messy strings) + RatingsSemantics + CleanerConfig
    │                                            (FrameLayout,
    │                                             InsufficientDataPolicy)
    ▼
1. config-vs-semantics check   (_string_utils.fold_collisions)
    ▼
2. reading the frame           (subject ids, rater columns, n_subjects)
    ▼
3. matching and encoding       (_string_utils.build_lookup, fold → int8 codes)
    ▼
4. dropping                    (_drop_utils.sweep_until_settled)
    ▼
5. unused categories
    ▼
Ratings + CleaningReport
```

## Dependencies

- `semantics`: `RatingsSemantics`, for declaring the task
- `data_objects`: `Ratings`, as the output
- `reports`: `CleaningReport`, `MatchingReport`, `CategoryReport`,
  `DropReport`, `DropPass`
- `contracts`: `EMPTY`, `INDEX_DTYPE`, `LABEL_DTYPE`,
  `MIN_RATINGS_PER_RATER`, `MIN_RATINGS_PER_SUBJECT`
- `yaml_utils`: `refuse_unknown_keys`
