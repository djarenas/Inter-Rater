# Cleaners

The preferred way to build a `Ratings`. A `RatingsCleaner` takes a messy
pandas DataFrame and turns it into a validated `Ratings`, with a receipt
(`CleaningReport`) for everything that changed.

## Configuration layer

Every decision the cleaner makes is declared before the data is seen.
Three objects hold those decisions, bottom-up:

| Class                    | What it declares                                        |
|--------------------------|---------------------------------------------------------|
| `FrameLayout`            | Whether the frame's column labels must match the declared raters (otherwise raters are taken by position), and which column (if any) holds subject IDs. |
| `InsufficientDataPolicy` | Minimum ratings per rater and per subject for dropping thin data. Sweeps repeat until nothing more falls below them. |
| `CleanerConfig`          | Case sensitivity, whitespace stripping, missing-value markers, value repairs, policies for unknown responses and unused categories, plus the two delegates above. |

The keys, as written in a cleaner YAML:

| Key | Default | What it sets |
|---|---|---|
| `frame_layout.use_column_names` | `true` | Column labels must equal the declared rater names; `false` takes raters by position |
| `frame_layout.subject_id_col` | `null` | The column holding subject ids; `null` numbers the subjects |
| `case_sensitive` | `false` | Whether matching distinguishes case, for category names, `missing_values` and `value_map` keys alike |
| `strip_whitespace` | `true` | Trim before matching |
| `missing_values` | `['']` | A list of strings that mean no rating; a single string is refused, never split. Nulls are always missing |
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

The preferred entry point. Takes a DataFrame, a `RatingsSemantics`, and
optionally a `CleanerConfig`, and produces two things: a `Ratings` and a
`CleaningReport`.

The pipeline runs in this order:

- **Config-vs-semantics check**: repairs pointing at nonexistent
   categories, missing markers that collide with valid responses, and
   other contradictions between the two documents are caught before a
   single row is touched.
- **Frame checking**: subject ids, rater columns, `n_subjects`; decimal
   columns are refused.
- **String cleaning**: normalisation (case folding, whitespace
   stripping), missing-value detection, and value-map repairs, all in
   text space.
- **Encoding**: every cell that survived cleaning is mapped to its
   integer category code; everything else becomes `EMPTY`.
- **Dropping**: raters and subjects below the minimum rating
   thresholds are swept out, pass after pass until a pass drops
   nothing.
- **Unused categories**: a declared category nobody chose stops the
   run under `error`, or stays in K under `keep`.

All repair is accounted for. Everything that changes is counted,
attributed to the rule that caused it, and broken down per rater.

**Read the file as text.** Ratings are matched as strings, so a rater
column read as decimals is refused: pandas turns a numeric
column with a blank cell into float64, and `1` arrives as `1.0`. Use
`pd.read_csv(path, dtype=str)`.

## Private modules

| Module            | What it does                                            |
|-------------------|---------------------------------------------------------|
| `_string_utils.py`| `fold`, `fold_collisions`, `describe_folding`, `build_lookup`: string normalisation, finding different strings that fold alike, and lookup-table construction. Free functions over plain strings; the config and the cleaner call the same code so matching is guaranteed consistent. |
| `_drop_utils.py`  | `rating_counts`, `sweep_once`, `sweep_until_settled`, `distribution`: row/column dropping over the code array. Free functions over numpy; the cleaner supplies thresholds, gets back boolean masks. |

## Data flow

```
RatingsSemantics        CleanerConfig (FrameLayout, InsufficientDataPolicy)
        │                      │
        └──────────┬───────────┘
                   ▼
  config-vs-semantics check     (_string_utils.fold, fold_collisions)
                   │
   DataFrame ─────►│
                   ▼
  frame checking                (FrameLayout: subject ids, rater columns)
                   │
                   ▼
  string cleaning + encoding    (_string_utils.build_lookup)
                   │
                   ▼
  dropping                      (_drop_utils.sweep_until_settled)
                   │
                   ▼
  unused categories             (CleanerConfig.unused_categories)
                   │
                   ▼
        Ratings + CleaningReport
```

## Dependencies

- `semantics`: `RatingsSemantics`, `Categories` (ratings_cleaner)
- `data_objects`: `Ratings` (ratings_cleaner)
- `reports`: `CleaningReport`, `MatchingReport`, `CategoryReport`,
  `DropReport`, `DropPass` (ratings_cleaner)
- `contracts`: `EMPTY`, `INDEX_DTYPE`, `LABEL_DTYPE` (ratings_cleaner,
  _drop_utils); `MIN_RATINGS_PER_RATER`, `MIN_RATINGS_PER_SUBJECT`
  (insufficient_data_policy)
- `yaml_utils`: `refuse_unknown_keys` (cleaner_config, frame_layout,
  insufficient_data_policy)
- Outside the package: pandas, numpy, and PyYAML (only for
  `build_from_yaml`)
