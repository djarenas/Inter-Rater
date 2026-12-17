# Semantics

Semantic objects give context to the data containers holding ratings. A numpy
array of strings or integers does not record which categories were valid, how
many raters there should be, or whether every subject was meant to be rated
by everyone. Semantics declares the raters, the categories and what the data
should look like; this allows a `Ratings` object to hold the data, understand it,
and perform validations when appropriate.

## Categories

Categories own the responses a rater was allowed to give. The number of
possible categories, K, must be between 2 and 127: the ratings data container
stores each category's position as int8, so a larger scale is refused when it
is declared.

Three subclasses handle different measurement scales:

| Subclass              | Scale     | Distances                         |
|-----------------------|-----------|-----------------------------------|
| `UnorderedCategories` | Nominal   | None; every disagreement is equal |
| `OrderedCategories`   | Ordinal   | Derived from position (linear, or quadratic by default) |
| `WeightedCategories`  | Custom    | Supplied as an explicit weight matrix |

The base class (`Categories`) is abstract. `DistanceCategories` is the
intermediate ABC shared by `OrderedCategories` and `WeightedCategories`.
Both produce a weight matrix, from rank or from a matrix you supply.

Every kind can carry `labels`, display names for the printed forms
(`{"1": "include"}`); a label for a name not in `names` is refused.

`names` must be a list. A string is never split into names, at commas or
anywhere else, because a name may contain a comma. In YAML, a name with a
comma is quoted inside square brackets, or written as a block list:

```yaml
names: ["depression, with psychosis", none]

names:
  - depression, with psychosis
  - none
```

Unquoted, `[depression, with psychosis, none]` is three names to YAML.

`build_categories()` dispatches a plain dict to the right subclass,
which is the path YAML declarations take. A `weighted` spec gives its
matrix inline as `weights`, or names a YAML file (`names` and `matrix`) as
`weights_file`, read from the semantics file's folder; both at once is
refused.

The weights an analyzer uses come from here (`ordered` with a `weighting`,
or `weighted` with a matrix), through `Weights.build_from_categories`; the
analyzer configs declare none.

## RatingsSemantics

Sits between Categories and Ratings in the dependency chain. Holds:

- **raters**: names (list of strings) or a count (integer, which
  generates `rater0`, `rater1`, ...).
- **categories**: a `Categories` instance.
- **n_subjects**: optional expected subject count.
- **unique_subjects**: whether subject IDs must be unique (default True).

`build_from_yaml()` is the usual and preferred constructor. The semantics
YAML file becomes the rating task's declaration, and can be versioned with
the analysis. After this method reads the file, it hands the mapping to
`build_from_dict()`, which refuses unknown keys and reads a relative
`weights_file` from the semantics file's folder.
`to_dict()` is the inverse, so a corrected declaration can be written back
out.

The constructor refuses a string for `raters` (a string is a `Sequence`, so
"ann" would become three raters) and a bool for either integer field (a bool
is an `int`).

## Dependencies

- `contracts.py` (INDEX_DTYPE, MIN_RATERS, MIN_SUBJECTS)
- `yaml_utils.py` (refuse_unknown_keys)

No other subpackage. This is the bottom of the dependency chain.
