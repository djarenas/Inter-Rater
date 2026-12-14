# Analyzer Results

These classes are organized so that each coefficient gets its own result.
Every class descends from `PointEstimateResult`, which is the shape an
analyzer returns when it has estimated a single coefficient. It holds:

- `point_estimate`: the estimate.
- `confidence_interval`: required; a bootstrap interval holds its draws.
- `parts`: the observed and chance terms the point estimate was built
  from. They must rebuild it, as `(Po - Pe) / (1 - Pe)` or, for
  Krippendorff, `1 - Do / De`; Light's kappa has none (NotComputed). A
  result whose parts give a different number is refused at construction.
- `kappa_max`: the ceiling the raters' marginals allow, where that applies.
- `balance_profile`: ratings per subject.
- `rater_profile`: rater names, subjects rated by each, and their overlap.
- `agreement_profile`: prevalence and per-category agreement. Its raters must
  be `rater_profile`'s, in the same order.

```
PointEstimateResult
├── FleissKappaResult          is_exact
├── ScottsPiResult             is_exact
├── GwetsAC1Result             is_exact
├── BrennanPredigerResult      is_exact
├── KrippendorffAlphaResult    is_exact (always True)
└── IndividualMarginalResult   (internal: coefficients built from each rater's own marginals)
    ├── CohenKappaResult
    ├── CongerKappaResult
    └── LightKappaResult       n_pairs + pair_parts + pair_kappa_max
```

Every result also has `ci_method`, `weights_type`, `weight_matrix` and
`random_state` from `PanelResult`; Scott, Conger and Light always record
`"identity"`. The seed is in `summary()`, and the printed data line ends with
it (`seed 42`) when the interval is a bootstrap one. A parametric interval
used no random numbers, which results in `random_state=None` and no seed
printed; a result refuses a seed on a parametric interval and None on a
bootstrap one.

| Class                      | What It Holds                                   | Why It Exists                                                                 |
|----------------------------|--------------------------------------------------|-------------------------------------------------------------------------------|
| `PointEstimateResult`      | point_estimate, CI, parts, kappa_max, balance, rater and agreement profiles | Shared base for all single-coefficient results.                              |
| `IndividualMarginalResult` | (inherits `PointEstimateResult`)                  | Internal base for coefficients built from each rater's own marginals. Not exported. |
| `FleissKappaResult`        | is_exact                                         | Fleiss' kappa for multiple raters. Exact when balanced.                       |
| `ScottsPiResult`           | is_exact                                         | Scott's pi. No weights. Always balanced, so always exact.                     |
| `GwetsAC1Result`           | is_exact                                         | Gwet's AC1 (AC2 when weighted). Rejects `parametric_null` (not implemented).  |
| `BrennanPredigerResult`    | is_exact                                         | Brennan-Prediger coefficient. Exact when balanced.                            |
| `KrippendorffAlphaResult`  | is_exact (always True)                           | Krippendorff's alpha. Handles unbalanced data natively, so always exact.       |
| `CohenKappaResult`         |                                                  | Cohen's kappa for two identified raters. Weighted or unweighted.              |
| `CongerKappaResult`        |                                                  | Conger's kappa. No weights. Rejects `parametric_null` (not available).        |
| `LightKappaResult`         | n_pairs, pair_parts, pair_kappa_max              | Light's kappa: mean of C(n_raters, 2) pairwise Cohen's kappas, each pair's Po, Pe and ceiling keyed by the pair's positions in `rater_profile`. Always unweighted. |

## Why the fields differ by coefficient

The coefficients have meaningful differences between them and, from
experience, it is easy to mix them up. Having the objects in the chain of
analysis enforce each coefficient's rules helps when extending the package:
a result refuses a field its coefficient cannot have. For example:

**`is_exact`.** A boolean on whether the data is balanced. This is
relevant because for balanced data different literature references
give the same formula; unbalanced data is not as straightforward, so
Fleiss' kappa there uses one of the options, an approximation that weights
each subject equally. Interrater philosophy is that this choice should live
in the result object, and it therefore prints the approximation
information. In contrast, Gwet's AC1 and Brennan-Prediger print Gwet's
(2016) formula for missing ratings.
Scott is two raters with every subject rated twice, so it is always balanced.
Krippendorff was built to handle incomplete and unbalanced data: it works in
pairs of ratings, so missing data does not change the formula.
Cohen, Conger and Light carry no `is_exact`. Conger and Light refuse
incomplete data, and Cohen runs on the subjects both raters rated, so the
question does not arise.

**`ci_method` allowed values.** The result objects should have the logic
of what ci methods they can report. For example, Fleiss, Scott and Cohen accept
`"parametric_null"`, because a closed-form null variance exists for them.
Gwet, Conger, Brennan-Prediger, Krippendorff and Light allow only
`"percentile"` or `"bca"`, and refuse `"parametric_null"` saying the package
does not implement one. Clean result objects prevent future
implementations or extended features from feeding the wrong parameters to a
result.

**`weights_type` and `weight_matrix` are on the result.** Weighted Cohen's
kappa and unweighted Cohen's kappa are different statistics, and a result
must be able to say which one it is. The weights are declared in the
semantics of the ratings, not in the analyzer config, so the result is where
a reader finds them. `weights_type` names the scheme ("identity", "linear",
"quadratic" or "custom"); `weight_matrix` holds the matrix itself, as nested
lists in `summary()`, whenever the result is weighted, and is `None` when it
is not. The matrix is recorded every time, not only for "custom", because a
scheme's name pins down the numbers only together with the category order.
Present on Fleiss, Gwet (AC2 when weighted), Brennan-Prediger,
Krippendorff and Cohen. Scott and Conger (always unweighted) and Light (defined
as unweighted by Light 1971) always record "identity" and None.

## Chance models

Each result class declares `CHANCE_MODEL`, how its coefficient builds the
chance agreement. It belongs to the class, not to a result, so it is not a
field; `summary()` carries it as `chance_model`. The observed and chance
terms themselves are in `parts`.

| `CHANCE_MODEL`  | Coefficients            | Chance agreement built from                       |
|-----------------|-------------------------|---------------------------------------------------|
| `pooled`        | Fleiss, Scott           | category shares pooled over all raters            |
| `per_rater`     | Cohen, Conger, Light    | each rater's own category shares                  |
| `uniform`       | Brennan-Prediger        | 1/K for every category                            |
| `gwet`          | Gwet's AC1              | Gwet's own term on the pooled shares              |
| `krippendorff`  | Krippendorff's alpha    | pooled pairable ratings, drawn without replacement |

## Draws and the interval

A bootstrap interval holds its draws and checks them itself (see
`../ci_results/README.md`). `summary()` describes the draws with
`bootstrap_draws_mean` and `bootstrap_se`, computed over the usable (finite) draws, with the standard
error dividing by n - 1. Either is `None` when too few draws are usable. The
draw counts are in the interval's own summary, under `ci`.

## `IndividualMarginalResult` is internal

It groups Cohen, Conger and Light, as `IndividualMarginalAnalyzer` groups
their analyzers, and gives them `_marginal_rows`: each rater's marginals
from the agreement profile, which the children check their chance terms
against. Every result checks that the agreement profile's raters are
`rater_profile`'s, in order. It is a base, not an outcome, so it is
deliberately absent from `__all__`.

## Dependencies

- `..panel_result` (PanelResult), `..agreement_parts` (AgreementParts)
- `...data_profiles` (BalanceProfile, RaterProfile, AgreementProfile)
- `...not_computed` (NotComputed)
- `..ci_results` (CIResult, BootstrapCIResult, BCABootstrapCIResult,
  ParametricCIResult)
- `numpy`
