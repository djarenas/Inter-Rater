# Changelog

Format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

The package is in beta (see the PyPI classifier). Versions are numbered
major.minor.patch, but until a stable release any version may contain
breaking changes; they are listed under "Breaking".

## [2.3.1] - 2026-12-22

### Fixed

- The caveat on the Fleiss and Scott `parametric_null` test gave its size
  as "about 0.06 to 0.07" and put the excess down to Fleiss, Nee & Landis's
  bias term. Over 36 settings (15 to 40 subjects, 2 to 4 raters, 2 or 3
  categories) the test rejects at 0.047 to 0.078 at alpha = 0.05 (median
  0.064). With the null mean -1/(Nn - 1) it rejects at 0.047 to 0.070
  (median 0.056), so the normal approximation at small N is the rest. The
  testers README and the docstrings now say so, and the simulation is in
  `analyses/parametric_null_size/`.
- The hypothesis-test figure printed "p = 0.0000" for a z-test with a very
  small p-value. It now prints "p < 0.0001".
- A misspelled `tester_method` key (`tester_metod`, say) got no "did you
  mean", because the list of valid keys left `tester_method` out. It is in
  the list now.

## [2.3.0] - 2026-12-20

### Breaking

- Scott's pi and Gwet's AC1 are named like the other coefficients, without
  the possessive:
  - `ScottsAnalyzer` → `ScottPiAnalyzer`, `ScottsConfig` → `ScottPiConfig`,
    `ScottsPiResult` → `ScottPiResult`, `GwetsAC1Result` → `GwetAC1Result`.
  - The coefficient key `"scotts_pi"` → `"scott_pi"`, in Python and in
    YAML (`coefficient_to_compute`).
  - Modules: `scotts_analyzer.py` → `scott_pi_analyzer.py`,
    `scotts_config.py` → `scott_pi_config.py`, `scotts_pi_result.py` →
    `scott_pi_result.py`, `gwets_ac1_result.py` → `gwet_ac1_result.py`.

  The printed names ("Scott's π", "Gwet's AC1") are unchanged.
- The top level now exports what a user builds, plus `Ratings`, `EMPTY`
  and `NotComputed`. These 34 names moved out; import them from their
  subpackage:
  - `interrater.intermediates.results`: `PointEstimateResult`, the eight
    per-coefficient results (`FleissKappaResult` and so on),
    `PairwisePermutationResult`, `SubsetPermutationResult`,
    `MultiKSubsetResult`, `HypothesisTestResult`, `AgreementParts`,
    `CIResult` and its subclasses (`BootstrapCIResult`,
    `PercentileBootstrapCIResult`, `BCABootstrapCIResult`,
    `EmptyBootstrapCIResult`, `ParametricCIResult`).
  - `interrater.intermediates.data_profiles`: `BalanceProfile`,
    `RaterProfile`, `RaterSharedMatrix`, `AgreementProfile`,
    `PrevalenceBiasIndex`.
  - `interrater.reports`: `CleaningReport`, `MatchingReport`,
    `DropReport`, `DropPass`, `CategoryReport`.
  - `interrater.semantics`: `Categories`, `build_categories`.
  - `interrater.injectors`: `RaterInjector`, `InjectorConfig`.

- `RatingsSemantics` and the category classes are read-only once built,
  as `Ratings` already was: setting or deleting an attribute raises, a
  category set's `labels` is a read-only mapping, and a weighted set's
  `weights` a read-only copy of the matrix given. Before, a Ratings could
  be changed through its semantics (`ratings.semantics.raters = ...`)
  and fail later, in an analyzer, with a shape error. Build a new object
  to change one.

- `PAIRWISE_PERMUTATION_COEFFICIENTS` and `SUBSET_PERMUTATION_COEFFICIENTS`
  moved from `interrater.contracts` to
  `interrater.analyzers.coefficient_support`. `contracts` now holds only
  the data contracts, guards and print limits.

- Hypothesis tests are rebuilt around the choice of H₀. The
  `hypothesis_test` block takes `tester_method` (default
  `within_rater_shuffle`), which picks the test, its config and its result;
  `method` and `scheme` are refused, with a message naming `tester_method`.
  There is one config, tester and result class per test, in the same tree
  (`configs/hypothesis_test_configs/`, `analyzers/hypothesis_testers/`,
  `intermediates/results/hypothesis_test_results/`). The p-values do not
  change.
- The printed H₀ follows the test: "H₀: <coefficient> = 0" only when the
  test's null makes the coefficient 0 in the population, otherwise H₀ in
  words with the null mean. Under `within_rater_shuffle`, Fleiss' kappa now
  prints "H₀: raters rate independently, each at their own rates (Fleiss'
  κ null mean -0.001)". The parenthesis names the tester method:
  "(within_rater_shuffle: 5000 draws, seed 42)".
- `HypothesisTestResult` is the base of the result tree. Its `method` and
  `scheme` fields are gone (the class says which test ran, through
  `TESTER_METHOD`), and so are the None fields of the test that did not
  run; `null_hypothesis` is new.
- `plot_null_distribution` is replaced by `HypothesisTestPlotter`
  (`HypothesisTestPlotter.build_from_result(result, bins=...).draw(ax)`),
  which draws every test.

### Added

- `analyses/bootstrap_vs_scipy/`: the package's percentile and BCa
  intervals compared with `scipy.stats.bootstrap` on five datasets.
- `analyses/paper_figures/`: one script per figure of the paper.
- `example_data/SR1_OSF2018/SR1_main_extremal_injector_config.yaml`: one
  added reviewer who always picks the majority category, on SR1's main
  round (Fleiss' κ 0.744 with it, 0.619 without).

- Three hypothesis tests: `uniform_guess` and `fixed_probability_guess`
  (Monte Carlo: raters guess uniformly, or with the probabilities given) and
  `bootstrap_wald` (z with the SE of the analyzer's bootstrap). Under
  uniform guessing every coefficient is 0, Gwet's AC1 and Brennan-Prediger
  included, so it is the test of "AC1 = 0" by a model of guessing.

### Changed

- The PyPI description no longer says the package is for systematic
  reviews only: it names rating tasks without ground truth, with
  systematic reviews as one example. Keywords add `content-analysis` and
  `annotation`.
- `guide/statistical_background.md` writes its equations in LaTeX and
  uses one notation throughout: N subjects, n raters, K categories,
  P_o and P_e.
- Example data: a leftover `# weighting: quadratic` comment is removed
  from `SR1_OSF2018/SR1_main_semantics.yaml` and
  `Gwet_example/gwet_cont3x3_semantics.yaml`.
- The README says how to fix printing on Windows when κ fails with
  `UnicodeEncodeError`.
- When a value matches nothing but only looks like a known one, such as
  `−1` typed with a minus sign (U+2212) instead of a hyphen, or a
  Cyrillic `о`, the cleaner's error names the character and its code
  point, and the category or marker it looks like.
- Errors from a config built inside another (a `hypothesis_test` block,
  an `injection` step, or a pairwise or subset config's
  `config_of_coefficient`) now carry the outer config's prefix, outer
  first: `[SubsetPermutationConfig] Error: [FleissKappaConfig] Error:
  [HypothesisTestConfig] Error: …`. Before, the outer prefixes were
  missing, so the message did not say where in the YAML the problem
  was.
- The category classes' errors start with their own prefix, like every
  other class: `[UnorderedCategories] Error: needs at least 2
  categories`, where it read `UnorderedCategories needs at least 2
  categories`. The ordered and weighted kinds no longer name themselves
  twice (`[OrderedCategories] Error: OrderedCategories needs …`).

- An analyzer computes its bootstrap draws once and keeps them, so the
  interval and the bootstrap Wald test read the same array.

### Fixed

- Specific agreement was described as the share of rater pairs involving
  the category that agree on it, which reads as a/(a+b+c); the value is
  2a/(2a+b+c). The legend, the printed profile and the docstrings now
  describe it correctly.
- Cohen's `parametric_null` test and interval, with one rater on a
  single category, printed z = inf and "reject". Kappa is 0 by
  construction there and its null variance is 0, so both are now
  refused, with a message pointing to the permutation test or a
  bootstrap interval.
- Comparing two results with `==` raised a ValueError: `BalanceProfile`
  holds an array, and `==` on two arrays gives an array of True/False
  values, not one. `BalanceProfile` and `RaterProfile` now compare by
  value; `RaterProfile` used to compare by identity, so two equal
  profiles were not equal.
- `repr` of a result printed `n_per_subject`, one number per subject.
  `BalanceProfile` now shows the number of subjects and how many had
  each number of raters.
- The analyzer, permutation and injector configs opened YAML files in the
  system's default encoding, so on Windows a file with a non-ASCII
  character failed to load. They now read UTF-8, as the semantics and
  cleaner configs already did.
- Four docstring examples in the analyzer and injector configs used a
  class without importing it.
- `from interrater import *` imported matplotlib, which `import
  interrater` avoids. The plotting names are now left out of `__all__`;
  they still import by name and show in `dir(interrater)`.
- When the insufficient-data drops removed every rater and subject, the
  cleaner blamed the categories ("never chosen by anybody"), or, with
  `unused_categories: keep`, said it needed 2 raters. It now says the
  drops left nothing, with the minimums, the counts left and the dropped
  raters, and whether lowering the minimums can help.
- `missing_values` and category `names` given as one string were split
  into characters: `missing_values: NA` became the markers `N` and `A`,
  and `names: xy` the categories `x` and `y`. A string is now refused,
  never split, at commas or anywhere else, since a name may hold a
  comma; the error suggests the list, as in `Did you mean ["NA"]?`. A
  single name holding a comma, such as YAML's `["x, y"]`, gets a hint
  in the fewer-than-two-categories error.
- A `value_map` key that matched a declared category but mapped it
  elsewhere (`no: maybe` with `no` a category) silently turned every
  such answer into the other category, leaving a category nobody could
  choose but K still counted. The cleaner now refuses it and says how to
  merge categories instead. A key that only restates its own category
  is still allowed.
- A negative `random_state` passed the analyzer and hypothesis-test
  configs, then failed inside NumPy when the analysis ran, with no
  prefix ("expected non-negative integer"). Both configs now refuse it,
  as the injector configs already did.
- BCa's acceleration could come from rounding alone: jackknife values
  differing by a few machine epsilons (twenty 0.0 and one 3.1e-15) gave
  a = -0.155. Values closer than 1e-12 of their size now count as
  identical, and give no acceleration.
- `example_data/SR1_OSF2018/SR1_main_pairwise_permutation_config.yaml`
  added a contrarian rater through an `injection` block, so this
  pairwise example gave 10 pairs instead of SR1's 6. The block is
  removed: mean Cohen's κ over the 6 real pairs is 0.607 [0.538, 0.674].
- A `hypothesis_test` inside a pairwise or subset config's
  `config_of_coefficient` was accepted and silently ignored: those
  analyses run no test. It is now refused, with where to put it instead.
- With every rating in one category, Fleiss', Scott's, Cohen's, Conger's
  and Light's kappa and Krippendorff's alpha returned a NaN point
  estimate with an empty interval. Chance agreement is complete there
  and the coefficient is 0/0, so the analyzer now stops with that reason
  and names the two coefficients defined there (Gwet's AC1 and
  Brennan-Prediger, both 1).

- A `hypothesis_test` block on a config that is not one coefficient's (for
  example `IndividualMarginalConfig`) was silently ignored; it is refused.
- The permutation test printed "H₀: κ = 0" for Fleiss' kappa, Scott's pi
  and Krippendorff's alpha under the within-rater shuffle, whose null does
  not make them 0 when raters use categories at different rates.

## [2.2.0] - 2026-12-13

### Breaking

- `BalancedRatings` is removed. No analyzer used it: `balanced_data_only`
  is checked through the panel's `BalanceProfile`, and
  `Ratings.check_my_balance()` answers the same question.
- `n_permutations` is renamed `n_resamples`: in `HypothesisTestConfig`
  (and so under `hypothesis_test:` in an analyzer YAML), on
  `HypothesisTestResult` and in its `summary()`, and as the argument of the
  permutation resampling functions. Every draw count in the package now has
  one name, as in scipy; the bootstrap's and the permutation test's are set
  separately. The old key is refused with the new name. Printed results are
  unchanged ("5000 permutations").
- `point` is renamed `point_estimate` everywhere: the attribute on every
  coefficient's result, `HypothesisTestResult` and `BCABootstrapCIResult`;
  the key in their `summary()`; and the arguments of `bca_ci` and
  `AgreementParts.reproduces`. A permutation
  result's `to_frame()` column `estimate` is renamed `point_estimate` too,
  so the same number has one name in the attributes, the summaries and a
  saved CSV. `point` said little on its own; `point_estimate` reads beside
  `confidence_interval` as a paper reports them.
- On every coefficient's result class, `COEFFICIENT` is renamed
  `COEFFICIENT_NAME` and `NAME` is renamed `PRINTED_NAME`; `SYMBOL` is
  unchanged. `COEFFICIENT` holds the name a config uses ("cohen_kappa"),
  not a coefficient, and `COEFFICIENT_NAME` is what the permutation and
  hypothesis-test results already call that string (`coefficient_name`).
- `BalanceProfile` has one field, `n_per_subject`. `is_balanced`,
  `subject_counts` and `raters_per_subject` are now properties worked out
  from it, so they can no longer be passed. Before, two contradictions were
  accepted: `is_balanced=False` on constant counts, and a balanced profile
  with any `subject_counts`. `n_per_subject` must hold integers.
  `n_raters_lower_bound` is renamed `max_raters_per_subject`, in the
  property and in `summary()`: with the counts route gone it is no longer
  a bound, just the most raters any subject had.

- The plotters (`AgreementProfilePlotter`, `BalanceProfilePlotter`,
  `RaterProfilePlotter`) and the reports (`CleaningReport`, `MatchingReport`,
  `CategoryReport`, `DropReport`, `DropPass`) take keyword arguments only.
  The reports lose their defaults: `MatchingReport`'s seven count dicts,
  `CategoryReport`'s `action`, `rare_threshold`, `unused` and `labels`, and
  `DropReport`'s three drop records are each passed. The cleaner now states
  the rare-category threshold, 10, which was `CategoryReport`'s default.
  With this, every dataclass in the package takes keyword arguments only.

- Every config (the analyzer, hypothesis test, permutation and injector
  configs) takes keyword arguments only: `FleissKappaConfig(n_resamples=4000)`,
  not `FleissKappaConfig(4000)`. Their defaults are unchanged.

- The profiles (`AgreementProfile`, `BalanceProfile`, `PrevalenceBiasIndex`,
  `RaterProfile`, `RaterSharedMatrix`) and the estimator parts
  (`EstimatorInput`, `NijMatrix`, `Weights`) take keyword arguments only.
  `EstimatorInput` no longer defaults `weights` and `subject_ids` to None,
  and `Weights` no longer defaults `kind` to "custom": each is passed, None
  or "custom" included.

- `NotComputed`, `AgreementParts` and the interval classes
  (`CIResult` and its children) take keyword arguments only, as the panel
  results already did: `NotComputed(reason="no overlap")`, not
  `NotComputed("no overlap")`.

- `HypothesisTestResult` follows the rules every other result does:
  - Every field is passed by name (`kw_only`), with no defaults. The
    fields of the method that did not run are passed as None, and a value
    there is refused.
  - A permutation test must record `null_distribution`, `n_permutations`,
    `scheme`, `random_state` and the three counts its p-value comes from;
    before, `scheme`, `random_state` and the counts could be left out.
    `alternative` is required for both methods, since both p-values
    depend on it.
  - It records `weights_type` and `weight_matrix`, checked as a
    `PanelResult` checks its own (the check is now the static method
    `Weights.check_weights`, called by both). A weighted
    test prints its weighting: `H₀: Cohen's κ (quadratic weights) = 0`.
    Before, a weighted and an unweighted test printed the same.
  - `coefficient` is renamed `coefficient_name`, as on the permutation
    results, and `null_variance_source` is renamed
    `null_variance_reference`, as `ParametricCIResult` calls the citation.
  - The coefficient is checked against `COEFFICIENT_RESULTS`;
    `TESTED_COEFFICIENTS`, a second copy of the same list, is removed.
  - `summary()` gives every field but `null_distribution`, under its own
    name, with None for the other method's fields; before, a key was
    present only when its value was.
  - `plot_null_distribution` no longer checks for the counts, which a
    permutation result now always has.

- `LightKappaResult.pair_parts` and `pair_kappa_max` are keyed by each
  pair's positions in `rater_profile`, e.g. `(0, 2)`, not by rater names:
  a result's rater names live in `rater_profile`, as for the permutation
  results. In `summary()`, each pair gives `raters` (names) and
  `positions` instead of `rater_a` and `rater_b`.

- A result's agreement profile must name the same raters as its
  `rater_profile`, in the same order. The agreement profile keeps its own
  copy of the names because it prints and plots on its own; the result now
  checks that copy. Before, only individual-marginal results checked, and
  only the number of raters.

- Every result records `random_state`, the seed the analysis was run
  with, and must be given it: an int, or None when no random draws were
  made, checked when the result is built, and in `summary()`. A result
  with a parametric interval must record None, and one with a bootstrap
  interval an int, as `HypothesisTestResult` already did for permutation
  and parametric tests. Permutation results always bootstrap, so they
  refuse None, and a pair's or subset's result must record the same seed
  as the permutation result that holds it, since each unit's bootstrap is
  spawned from that seed.

- The default hypothesis test alternative is now `greater` (agreement above
  chance), not `two-sided`. A config that does not set `alternative` gives
  a one-sided p-value; set `alternative: two-sided` for the old behaviour.

- `random_state` must be an int everywhere: analyzer configs, injector
  configs and the resampling functions. `None` (unseeded randomness) is
  refused, so every run can be reproduced. The default stays 42.
  `HypothesisTestResult.random_state` is still None when the test was not
  a permutation test.

- Analyzers are built from `Ratings` only. `build_from_nij_matrix()` and
  `estimate_from_nij_matrix()` are removed from every group analyzer, as are
  `BalanceProfile.build_from_nij_matrix()`,
  `AgreementProfile.build_from_nij_matrix()`,
  `BalanceProfilePlotter.build_from_nij_matrix()`,
  `PrevalenceBiasIndex.build_from_counts()` and the resampling functions
  `subject_bootstrap_from_nij_matrix()` and
  `subject_jackknife_from_nij_matrix()`. The counts route was a second copy
  of every group analyzer's setup, kept in step by hand, and it read K from
  the width of the table it was given rather than from a declared
  semantics. Results on the ratings route are unchanged.
- Passing `None` as ratings now raises `TypeError` in every analyzer.
- `column_shuffle()` and `scheme="column_shuffle"`, kept in 2.1.0 only to
  name their replacement `within_rater_shuffle`, are removed.
- `NijMatrix` and `Weights` are no longer exported at the top level. Nothing
  public takes an `NijMatrix` since the counts route was removed, and
  weights are declared in the semantics. Both remain importable from
  `interrater.intermediates.estimator_parts`.
- `rater_combinations` moved from `agreement_functions/` to
  `permutation_analysis/`, its only user; it computes no agreement.
  `over_subsets`, `over_pairs`, `unit_problem` and `estimate_unit` renamed
  to `estimate_subsets`, `estimate_pairs`, `subset_problem` and
  `estimate_subset`. `leave_one_rater_out` and
  `subjects_per_leave_one_out` removed: nothing used them, and
  `leave_one_rater_out` skipped the rule every other subset goes through.
- Every agreement coefficient function takes one `EstimatorInput` and
  reads K and the weights from it: `fleiss_kappa`, `scotts_pi`, `gwet_ac1`,
  `brennan_prediger`, `percent_agreement`, `krippendorff_alpha` (which took
  an `NijMatrix` and a `weights` argument) and `cohen_kappa` (which took a
  separate `weights`). Their parts (Po, Pe, Do, De) still take an
  `NijMatrix`. Coefficients without a weighted form (Scott, AC1, Conger,
  Light) refuse non-identity weights instead of ignoring them.
- `subject_bootstrap()` and `subject_jackknife()` take an `EstimatorInput`
  and yield `EstimatorInput`s, so every draw keeps K and the weights. The
  draws are the same rows as before, and results are unchanged.
- What only the counts route produced is gone with it: a result's
  `rater_profile` must be a `RaterProfile` (no longer `NotComputed`),
  `AgreementProfile.rater_marginals` is always a dict, and
  `PrevalenceBiasIndex` always has both raters and both one-sided counts.
  `PrevalenceBiasIndex.n_disagree` is now worked out from those counts
  instead of passed in. A printed result says "3 raters", never "at least
  3 raters".
- `WeightableGroupConfig`, `NoWeightGroupConfig`,
  `WeightableIndividualConfig`, `NoWeightIndividualConfig`,
  `WeightableGroupAnalyzer` and `WeightableIndividualAnalyzer` are removed.
  Until 2.1.0 the config classes held or refused `weights_type` and
  `custom_weights_path`; since weights moved to the semantics they did
  nothing. Leaf configs inherit `GroupCoefficientConfig` or
  `IndividualMarginalConfig` directly. Fleiss, Brennan-Prediger,
  Krippendorff and Cohen set `_ACCEPTS_WEIGHTS = True`; the others refuse
  weighted semantics as before. Error chains no longer name the removed
  classes.
- `interrater.analyzers` no longer exports `Analyzer`, `GroupAnalyzer`,
  `percentile_ci` or `bca_ci`. The bases are not built directly, and the
  interval functions are called by the analyzers. All four remain
  importable from their own modules.
- `MIN_RESAMPLES_PERCENTILE` and `MIN_RESAMPLES_BCA` are no longer
  importable from `analyzers.ci_methods`, which only re-exported them;
  import them from `intermediates.results.ci_results.bootstrap_ci_result`,
  where they are defined.
- `check_complete` is now a static method of `IndividualMarginalAnalyzer`
  instead of a function in its module. Conger and Light call
  `self.check_complete`; the permutation analyses call
  `IndividualMarginalAnalyzer.check_complete`.
- `contracts.SUBJECT_BOOTSTRAP_COEFFICIENTS` is removed. No code read it,
  and its docstring said every resampling function checked it.
- `CleaningReport` no longer prints a "CATEGORIES" warning when K changes.
  The cleaner has not removed a category since 2.1.0
  (`unused_categories: drop` is refused), so the block could not run.
  `k_changed` stays.

### Added

- Every coefficient's result class declares `CHANCE_MODEL`, how it builds
  its chance agreement: "pooled" (Fleiss, Scott), "per_rater" (Cohen,
  Conger, Light), "uniform" (Brennan-Prediger), "gwet" (AC1) or
  "krippendorff" (alpha). The five values are `CHANCE_MODELS` in
  `point_estimate_result`. It is in `summary()` as `chance_model`, for a
  coefficient's result and for a permutation result, so saved summaries of
  different coefficients can be grouped by it. Printed results are
  unchanged.
- `example_data/Krippendorff2011`: the worked example in Krippendorff
  (2011), 4 observers by 12 units with 7 missing cells. Alpha reproduces
  his nominal value (0.743) and, through quadratic weights on the evenly
  spaced 1-5 scale, his interval value (0.849). His ordinal and ratio
  distances are not implemented.
- Krippendorff's alpha says how its interval was drawn: its printed form
  ends with "subjects resampled, not pairs", and its docstring explains
  that Krippendorff's own software resamples pairs of ratings, which Zapf
  et al. (2016) found under-covers, so the intervals differ while the
  point estimate matches.
- `CleanerConfig.rare_threshold` (10 by default, at least 1): below it, the
  cleaning report marks a used category rare. It was fixed at 10 in the
  cleaner; a small study may want a lower one and a large study a higher
  one. It changes no data and no statistic, and a config YAML without it
  still loads. A cleaning report's saved config now records it.
- `BootstrapCIResult.notes()`: what a row in a table of intervals says
  beside the bounds (a fallback, a method that never ran, failed draws).
  The permutation printouts and the interval's own printed form use it, so
  the phrases are written once. It replaces the module function
  `interval_notes` in `permutation_result.py`; `has_weighted_form` there
  is removed too, since `_accepts_weights()` gives the same answer.
- `example_data/Synthetic_with_drops`: a made-up screening where the
  cleaner drops three raters and five subjects over three passes, each a
  cascade from the one before. Its printed cleaning report is a worked example in
  `reports/README.md`, and a test fails if the two ever differ.

- `AgreementProfilePlotter`, built from `Ratings` or a coefficient's result
  like the other profile plotters. `draw_rater_marginals()` shows each
  rater's share in each category; `draw_specific_agreement()` shows each
  category's prevalence and specific agreement, with the values written on
  the bars.

- Parametric results name their null variance: `HypothesisTestResult`
  gains `null_variance_source` (required for `parametric_null`) and
  `ParametricCIResult` gains `variance_reference`. Both are printed, e.g.
  "Fleiss, Nee & Landis (1979), Eq. 12" for Fleiss and Scott, "Fleiss,
  Cohen & Everitt (1969), Eq. 9" (Eq. 14 unweighted) for Cohen.

- `HypothesisTestResult` records the permutation `scheme` and
  `random_state`, in its printout and `summary()`, so a permutation test can
  be rerun from its result alone. Both are None for `parametric_null`, and a
  parametric result that sets them is refused.
- A two-sided permutation result's printout says how its p-value was made:
  "Two-sided p is twice the smaller one-sided p (Fisher's rule; Kulinskaya
  2008)". `compute_permutation_p_value` documents the +1 (Phipson & Smyth
  2010) and the doubling (Kulinskaya 2008).

- Gwet's AC2, the weighted AC1. `GwetAC1Analyzer` computes it when the
  semantics declares ordered or weighted categories, as Fleiss' kappa does;
  pairwise and subset permutation accept it too. The chance term is
  T_w / (K (K - 1)) * sum_j p_j (1 - p_j), with T_w the sum of the weights
  (Gwet 2021, Handbook, 5th ed., Chapter 4). It matches irrCAC on all
  10 weighted cases in `analyses/external_validation/`. `GwetsAC1Result`
  gains `weights_type` and `weight_matrix`, and its data line says "(AC2)"
  when weighted. Unweighted AC1 is unchanged.
- `analyses/external_validation/`: the package compared with irrCAC and irr
  (R), and statsmodels, scikit-learn and krippendorff (Python), on the
  shipped datasets. 192 estimates and null standard errors are compared; all
  agree within the tool's rounding except irr's `kripp.alpha` on complete
  data with more than 2 raters, where the package, irrCAC and krippendorff
  agree with each other. `tests/test_example_data/test_external_validation.py`
  checks the package against the saved values on every push.
- Every result's `summary()` records the package version as
  `_package_version`: coefficient results, permutation results (pairwise,
  subset, multi-k) and `HypothesisTestResult`. Configs and the cleaning
  report already did.
- `agreement_functions` exports `light_kappa`, `cohen_parts`,
  `conger_parts` and `light_pair_parts`, which were defined there but not
  listed.

### Fixed

- A permutation test on Gwet's AC1 or Brennan-Prediger printed
  "H₀: Gwet's AC1 = 0", but a shuffle tests whether raters rate
  independently, and these two are not 0 under that null (with 90%
  prevalence, independent raters give AC1 near 0.78). The p-value was
  right; the label was not. Their printed result now reads "H₀: raters
  rate independently (Gwet's AC1 null mean 0.788)". The kappa family and
  alpha are 0 under independence and still print "= 0".

- Ordered or weighted semantics with two categories crashed every
  weightable coefficient (Fleiss, AC1, Brennan-Prediger, alpha, Cohen) and
  the pairwise and subset analyses, after the bootstrap had run. With two
  categories the weights are the identity, and the analyzers labeled the
  parts unweighted while the result kept the declared weighting. The parts
  now record the declared weighting; the number equals the unweighted one,
  as it must.

- `build_from_dict` on `DistributionInjectorConfig`,
  `PooledInjectorConfig` and `RaterBootstrapInjectorConfig` turned the
  list in the caller's dict into a tuple. It now leaves the dict as it
  was.
- The coefficient results' docstrings still said they inherit `point`
  after its rename to `point_estimate`.
- A number from numpy is accepted wherever a Python number is, in every
  result. A result's `point` and `kappa_max`, `AgreementParts`' observed
  and chance terms, Light's pair ceilings, and an interval's bounds and
  alpha refused `np.float32` or `np.int64`, since those are not
  subclasses of float or int. `summary()` now gives `point`,
  `mean_over_pairs` and `mean_over_subsets` as plain floats, where a numpy
  value used to pass through. A hypothesis test also refused an undefined
  (NaN) point only when it was a Python float; it now refuses a numpy NaN
  too. bool is still refused.
- The resampling functions' `n_permutations` and `n_resamples`, and the
  rater indices in a pairwise or subset result's keys, accepted True or
  False as a number (bool is a subclass of int, PEP 285). They now refuse
  bool and accept numpy integers. The configs already refused it, so only
  code calling these directly was affected.
- `MultiKSubsetResult.to_frame()` raised a bare `NotImplementedError`: it
  inherited `to_frame` without the pairs or subsets it reads. It now
  stacks each k's frame into one, with a first column `k`.
- `MultiKSubsetResult` did not check each k's seed: a k could record
  another `random_state` than the analysis it came from. Each k must now
  record the parent's, as each pair or subset must record its
  container's.
- A pairwise or subset result accepted fewer pairs or subsets than the
  panel has, if `n_pairs` or `n_subsets` was lowered to match, which made
  its mean an average over part of the panel. The count must now be
  C(n_raters, k), as the docstrings said; an analysis keeps every
  combination, a `NotComputed` one included.
- Several result fields accepted True or False as a number: `n_pairs`,
  `n_subsets`, `subset_k`, multi-k's `ks`, `mean_over_pairs`,
  `mean_over_subsets`, and a hypothesis test's `p_value`, `alpha`,
  `point`, `z_statistic` and `null_variance`. In Python, `bool` is a
  subclass of `int` (PEP 285), so `n_pairs=True` passed as 1. They now
  refuse bool, as the other numeric fields already did, and accept numpy
  numbers.
- Comparing two `HypothesisTestResult`s with `==` raised a ValueError:
  `null_distribution` is an array, and `==` on two arrays gives an array
  of True/False values, not one. It is now left out of `==` and `repr`,
  as a bootstrap interval's `draws` already were.
- `ScottsAnalyzer` checked for two raters before the injection, so an
  injected rater gave Fleiss' kappa under Scott's name. It now checks
  after.
- `NijMatrix.build_from_dataframe` cast to integers before checking, so
  1.5 became 1 without an error. It now refuses any non-integer column with
  a `TypeError`, including one of whole floats such as 1.0.
- `example_data/README.md` said Gwet's AC1 refuses ordered and weighted
  semantics; it computes AC2. The weighted table gains an AC1/AC2 column.
- `guide/rater_substitution.md` described the 20%-noise echo as guessing;
  its noise picks a category no rater used. The conformist and contrarian
  bracket most added raters but are not strict bounds on kappa.
- The PyPI description no longer advertises "simulated ratings with known
  truth", which is planned, not shipped.

### Changed

- The cleaner configs' errors start with their own prefix and a colon:
  `[CleanerConfig] Error: case_sensitive must be a boolean`, where it read
  `[CleanerConfig] Error.case_sensitive`. `FrameLayout` and
  `InsufficientDataPolicy` have their own prefix, and through
  `CleanerConfig.build_from_dict` the two chain:
  `[CleanerConfig] Error: [FrameLayout] Error: use_column_names ...`.
- `example_data/Statistical_background/` holds one folder per dataset
  (`professors/`, `strict_grader/`, `pathologists/`, `prevalence_sweep/`,
  `biopsies_2raters/`, `biopsy_panel/`, `abstracts/`), each with its data,
  semantics, cleaner config and a new analyzer config, so a folder can be
  used on its own. `reproduce_page.py` reads each dataset's analyzer config
  instead of settings written in the script; its point-only datasets now
  use 1000 resamples rather than 250, and every checked value is unchanged.
- The top-level README's examples and `guide/rater_substitution.md` read
  their configs from `example_data/SR1_OSF2018/` instead of building them
  in code: `SR1_prelim_analyzer_config.yaml` for Fleiss' κ, and two new
  files, `SR1_prelim_cohen_pairwise_permutation_config.yaml` and
  `SR1_prelim_extremal_injector_config.yaml`. The printed results are
  unchanged. The `build_from_yaml` examples in `AnalyzerConfig` and
  `InjectorConfig` name these files.
- A hypothesis test's printout names its method like an interval does:
  `(method: permutation, 5000 permutations, within_rater_shuffle, seed
  42)` and `z = 3.42, two-sided p = 0.000600 (method: parametric null,
  null variance: …)`.

- Every result runs its parents' checks before its own. The pairwise,
  subset and multi-k results, and Light's `n_pairs`, used to check their
  own fields first. Valid results are unaffected; an object with several
  things wrong now reports the inherited one first.

- `LightKappaResult` is now an `IndividualMarginalResult`, as
  `LightKappaAnalyzer` is an `IndividualMarginalAnalyzer`.

- Printed intervals name their method as `method: percentile`, `method:
  bca` or `method: parametric null`. An interval that ran another method
  than asked says `method: percentile [bca requested]`, and one where
  nothing ran says `method: none [bca requested]`. A result with a
  bootstrap interval prints its seed on the data line (`seed 42`), as do
  permutation results; a parametric interval, which has no draws, does not.

- `AnalysisResult` is renamed `PanelResult` (`panel_result.py`): it is
  the root of the results that describe a coefficient on a panel of
  raters, and `HypothesisTestResult`, also produced by an analysis, is not
  one. It now holds and validates the panel's profiles, `ci_method`,
  `weights_type` and `weight_matrix` for every result. Scott,
  Conger and Light results record `weights_type="identity"` and
  `weight_matrix=None`. A weighted result must record its matrix, and
  every result must state `weights_type` and `weight_matrix`: they have no
  defaults.

- `BootstrapCIResult` is now abstract, with three children that check
  themselves when built: `PercentileBootstrapCIResult` (its bounds must be
  the quantiles of its draws), `BCABootstrapCIResult` (it holds the point
  and the jackknife estimates, and its acceleration, bias correction and
  bounds must follow from them and its draws) and `EmptyBootstrapCIResult`
  (every draw failed). Before, only the counts were checked, never the
  bounds. The draws live on the interval (`draws`), and
  `bootstrap_distribution` and `bootstrap_distribution_of_mean` are gone
  from the results. `percentile_ci` and `bca_ci` use the classes' own
  `compute_*` methods, so the formula exists once.

- `method_intended` and `method_used` move from `BootstrapCIResult` to
  `CIResult`, so every interval records the method asked for and the one
  that ran. A `ParametricCIResult` records `parametric_null`, or
  `method_used=None` when the formula gave no bounds. A `PointEstimateResult`
  is refused when its `ci_method` is not its interval's `method_intended`.

- The `parametric_null` warnings no longer quote widths measured on this
  package's own datasets, and a `ParametricCIResult` prints "width assumes
  coefficient = 0" instead of "kappa = 0", since Scott's pi uses it too.
  The null variance is now cited to the papers that give it for testing:
  Fleiss, Cohen & Everitt (1969, p. 324) and Fleiss, Nee & Landis (1979,
  p. 974).

- A `PointEstimateResult` must have a confidence interval:
  `confidence_interval=None` is refused. The analyzers always compute one.

- Results are built by keyword only: every attribute of a `PanelResult`
  and its subclasses is passed by name, e.g. `FleissKappaResult(point=...,
  confidence_interval=..., ...)`.

- `AgreementParts.coefficient()` is renamed `compute_coefficient()`, a verb
  for a method that computes. It behaves the same.

- `ConvergenceTest` is renamed `ConvergenceTestConfig` and moved to
  `analyzers/configs/convergence_test_config.py`. The field on every
  analyzer config is renamed `convergence_test_config`, matching
  `hypothesis_test_config`; `convergence_test` still works in YAML as an
  alias. It is still a stub, and anything but null is refused.

- `PermutationConfig` is now abstract, as its docstrings always described
  it: build `PairwisePermutationConfig` or `SubsetPermutationConfig`.
  Building the base directly now raises `TypeError`. Its
  `build_from_dict` could never turn `config_of_coefficient` into a
  config, so no YAML could have used it.

- `FleissKappaAnalyzer` no longer converts ratings to `BalancedRatings`;
  `GroupAnalyzer` already refuses unbalanced data under
  `balanced_data_only: true`, now with its message. Fleiss and Scott use
  `category_proportions` instead of their own copies. Results are unchanged.

- `permutation_p_value_from_counts` is renamed `compute_permutation_p_value`,
  a verb like the package's other helpers that do something, and is now a
  static method of `HypothesisTestResult`, whose validation uses it.

- The permutation test is written once, as `Analyzer._permutation_test`,
  instead of once in each of the 8 analyzers. `hypothesis_test()` stays
  abstract: each analyzer calls `_permutation_test`, and Fleiss, Scott and
  Cohen also offer `_parametric_null_test`. P-values, null distributions and
  error messages are unchanged (checked on 372 runs). `AgreementProfile` is
  built by one `Analyzer._agreement_profile` instead of four copies.

- AC1 and Brennan-Prediger results print "unbalanced data: Gwet (2016)
  formula for missing ratings" instead of "Gwet (2014)". The formula is
  unchanged; the citation is now to Gwet (2016), Educational and
  Psychological Measurement 76(4), Appendix A, which was checked against the
  paper. Brennan-Prediger's weighted chance term is cited to irrCAC 1.4
  (`bp.coeff.raw`) instead of Gwet (2014).

- Example data: `Gwet_example/gwet_cont3x3_data_nij.csv`,
  `Synthetic_2raters/synthetic_2raters_data_nij.csv` and `Unbalanced_nij/`
  are removed; the first two duplicated ratings files already there. Fleiss
  (1971) is published as counts only, so `example_data/made_up_ratings.py`
  turns its counts into Ratings in memory, with made-up rater slots. It is
  not part of the package, and no file of made-up ratings is kept.
- Every analyzer builds its `EstimatorInput` (array, K from the semantics,
  weights) once, in `Analyzer`, and computes the point and every resample
  from it. Before, only Cohen, Conger and Light did, and the group
  analyzers read K separately.
- Example data: SR3, SR4 and SR5 files renamed to `SR3_*`, `SR4_*` and
  `SR5_*`; `SR5_CocCardio/` renamed to `SR5_SciRep2020/`. Each systematic
  review dataset now cites its paper.
- Plot wording: `plot_subset_sorted`'s title reads ", sorted by value"
  instead of " — sorted by value", and `plot_pairwise_permutation`'s legend
  reads "Hollow: no CI (every draw failed)", as the two subset plots do.
- Docstrings and READMEs across the package were checked against the code
  and the cited papers, folder by folder: stale claims removed, references
  in APA style, American spelling. The Fleiss and Scott `parametric_null`
  docstrings now say that the bias term of Fleiss, Nee & Landis (1979)
  overstates the bias for small N, so the test can reject slightly more
  often than alpha.

## [2.1.0] - 2026-11-12

### Breaking

Several of these break code or configuration that ran on 2.0.0. The minor
version does not warn you, so this section does.

- `result.confidence_interval` is a `CIResult`, not a tuple. Use `.lower` and
  `.upper`. `summary()` still emits `ci_lower` and `ci_upper`.
- `bca_ci()` takes a fourth argument, `jackknife_estimates`.
- `percentile_ci()` and `bca_ci()` return a `BootstrapCIResult`, not a tuple.
- `scipy_bca_ci()` is removed; `bca_ci()` is the one implementation, checked
  against Efron & Tibshirani (1986) in `tests/test_analyzers/test_ci_methods.py`.
- `interrater.intermediates.panel_results` is now
  `interrater.intermediates.results`. Top-level imports are unchanged.
- `intermediates/ci_methods.py` is removed; the module is
  `analyzers/ci_methods.py`.
- Subset permutation intervals resample subjects rated by at least two of the
  k raters, not only those all k rated. Numbers change on partially crossed
  data; balanced data is unaffected. See
  `intermediates/results/permutation_results/README.md`.
- Weights are declared in the semantics, not the analyzer config.
  `weights_type` and `custom_weights_path` are removed from every config; a
  config that still has them, including one nested in a pairwise or subset
  config, is refused with a message saying so. For a
  weighted coefficient, declare categories `kind: ordered` with `weighting`,
  or `kind: weighted` with `weights` or `weights_file`.
- `rater_jackknife()` and `rater_subset()` are removed from
  `resampling_functions`. Nothing in the package called them: subset
  permutation builds its combinations in `agreement_functions` and takes
  columns with `EstimatorInput.select_raters()`.
- `Weights.build_from_type()` is removed. It read the `weights_type` key,
  which 2.1.0 also removes; use `Weights.build_from_categories()`, or
  `Weights.linear()` / `Weights.quadratic()` directly.
- `PairedRatings` is removed. No analyzer took it: Cohen and Scott check
  for two raters themselves, and `Ratings` already requires every subject
  rated at least twice, so two raters can have no gaps. Use `Ratings`.
- Fleiss' kappa, Brennan-Prediger, Krippendorff's alpha and Cohen's kappa
  now use the weights a semantics declares. In 2.0.0 an ordered or weighted
  semantics was silently ignored, so results on such data change.
- Scott's pi, Gwet's AC1, Conger's kappa and Light's kappa refuse ordered
  or weighted semantics, since they have no weighted form. Use a semantics
  with `kind: unordered` for them.
- Conger's and Light's kappas require complete data, every rater rating
  every subject, as Conger (1980) and Light (1971) define them. Data with
  missing ratings is refused by their analyzers, and Conger's by pairwise
  permutation, with a message naming the coefficients that handle missing
  ratings. 2.0.0 ran on such data: Conger took chance and observed agreement
  from different subjects, and Light averaged pairs over different subjects.
- Subset permutation applies the coefficient's `balanced_data_only` to each
  subset. Fleiss' kappa defaults to `true`, so on a panel whose subsets are
  unbalanced it is refused unless `config_of_coefficient` sets
  `balanced_data_only: false`; 2.0.0 ignored the setting and ran the
  approximation. Pairs are always balanced on their shared subjects.
- Cohen's, Conger's and Light's configs refuse `balanced_data_only: false`,
  saying why it does not apply. Cohen and Conger used to set it to `true`
  with a warning; Light used to accept it. Cohen is always computed on the
  subjects both raters rated; Conger and Light need complete data. `true` is
  accepted, and is now Light's default, so a config moved from Fleiss'
  kappa still loads.
- `Ratings` refuses subjects with fewer than two ratings, and
  `build_from_nij_matrix` refuses count rows that sum to less than two.
  2.0.0 refused only subjects rated by nobody; a subject rated once joins no
  comparison either.
- The cleaner always drops until nothing more falls below the minimums,
  as `method: iterate` did. `method` is removed from `insufficient_data_drops`
  and `InsufficientDataPolicy`, and a config that still has it is refused
  with a message saying so. The default was `raters_first`; the one-pass
  methods could return raters and subjects below the declared minimums,
  including subjects rated once. What iterating leaves is the largest data
  meeting both minimums, the same whichever axis is swept first.
  `MAX_DROP_PASSES` and `DropReport.method` and `.converged` are removed.
- A `convergence_test` other than `null` is refused when the config is
  built: convergence diagnostics are not supported in this version yet.
  `estimate()` used to refuse it at run time, but pairwise and subset
  permutation and `hypothesis_test()` ran and ignored it.
- `rater_jackknife: true` is refused by every coefficient config: leave-one-rater-out
  is not supported in this version yet. 2.0.0's group configs (Fleiss, Scott,
  Gwet, Brennan-Prediger, Krippendorff) accepted it and silently did nothing.
- `build_from_nij_matrix` is always unweighted.
- `CustomWeightsInput` is removed. Nothing used it.
- `Weights.from_file` is removed, with its JSON, CSV and text formats.
  Custom matrices live in the semantics, inline or in a YAML `weights_file`.
- `unused_categories: drop` is removed. The cleaner no longer changes the
  declared categories; use `keep`, or remove the category from the
  semantics file.
- `RatingsSemantics.build_from_dict` rejects unknown keys, with a did-you-mean
  hint. A misspelt key such as `unique_subject` used to be ignored.
- `scheme="within_subject"` is removed from hypothesis tests. Shuffling the
  raters within a subject keeps the agreement the test is meant to break, so
  it cannot test whether agreement is above chance: Fleiss-type coefficients
  never change under it, and for Cohen-type coefficients only the chance
  term moves, so it detects raters using categories at different rates,
  not agreement. A config that names it is refused, with a message pointing
  to `within_rater_shuffle`.
- `scheme="column_shuffle"` is renamed `within_rater_shuffle`, and the
  function `column_shuffle()` is renamed `within_rater_shuffle()`. The new
  name says what it does: each rater's answers are shuffled across subjects,
  not the raters themselves. It is still the default. The old names are
  refused with a message giving the new one: the scheme in a config, and the
  function when called.
- Hypothesis tests take `alternative`: `"two-sided"` (default), `"greater"`
  or `"less"`, for both methods. In 2.0.0 Gwet's AC1, Brennan-Prediger and
  Krippendorff's alpha were one-sided and the other five two-sided, so the
  same data could give p = 0.02 under one coefficient and 0.99 under
  another. Their p-values change.
- Permutation p-values are (count + 1)/(B + 1) (Phipson & Smyth 2010), so
  they are never 0. Two-sided is twice the smaller tail, capped at 1,
  instead of comparing absolute values, which assumed the null was centred
  on 0. A shuffle whose value differs from the observed one only by rounding
  (within 100 machine epsilons of it) counts as a tie, at or beyond it in
  both tails, as in `scipy.stats.permutation_test`.
- `HypothesisTestResult` requires `coefficient`, the name of the
  coefficient tested (e.g. `"fleiss_kappa"`). Its printed form reads
  `H₀: Fleiss' κ = 0` instead of `H₀: point estimate = 0`.
- Category names, or `value_map` keys mapping to different categories, that
  differ only in case or surrounding spaces are refused. With the default
  case-insensitive matching they were silently merged: every answer for one
  was coded as the other.
- An analyzer built from a nij matrix refuses a config with `injection`.
  Injection builds a new rater from individual ratings, which a nij matrix
  does not have; it used to be skipped silently, so the result was reported
  as if the rater had been added.
- `percent_agreement` is no longer an active subset-permutation or
  subject-bootstrap coefficient. It had no analyzer or config, so it could
  not run; it is now a commented "Future" entry in both lists, and the
  `percent_agreement` function remains.
- `parametric_null` (interval and test) is refused on unbalanced data, and
  for Fleiss on weighted data, where its formulas do not apply. Two
  example-README rows now read "not computed".
- Each injection step is seeded with `[random_state, step_position]`.
  Chained steps with the same seed used to produce identical raters;
  injected raters now differ from 2.0, single steps included.
- Injector configs default to `random_state=42`, as every other config
  does; it was `None`, so an analysis with injection was unseeded unless
  each step set a seed. Pass `random_state=None` for fresh randomness.
- `summary()` replaces `bootstrap_n`, `bootstrap_mean` and `bootstrap_std`
  with `bootstrap_draws_mean` and `bootstrap_se`, over the usable draws; the
  counts are in the interval's summary. Results refuse draws that disagree
  with their interval.
- Per-pair and per-subset intervals are required on permutation results.
- The cleaner refuses rater columns read as decimals (pandas does this to a
  numeric column with a blank cell), with a hint to read the file with
  `dtype=str`. They used to fail as unknown values, with advice that would
  have emptied the column.
- `PermutationBootstrapMeanConfig` takes only `method`. The mean's draw count,
  `ci_method`, `alpha` and seed come from `config_of_coefficient`, as the
  per-combination intervals' do. `n_bootstraps`, `ci_method`, `alpha` and
  `random_state` are refused with where each moved, from a config or from
  Python; any other key is refused. Example values are unchanged.
- The independent mean requires `config_of_coefficient.ci_method:
  percentile`. BCa's acceleration needs a jackknife over the units the
  bootstrap resamples, and none matches the independent mean; it is refused
  when the config is built.
- `DropReport` takes two required fields, `min_ratings_per_rater` and
  `min_ratings_per_subject`: the drop rule it applied. Code
  that builds one by hand must pass them; the cleaner does.
- Pairwise and subset results keep every pair's or subset's bootstrap draws.
  2.0.0 kept them only up to 20 pairs or 120 subsets, after holding them
  through the whole run; `MAX_PAIRS_FOR_DISTRIBUTIONS` and
  `MAX_SUBSETS_FOR_DISTRIBUTIONS` are removed. `keep_draws: false` (below)
  leaves them out.
- The independent mean is built while the per-pair or per-subset bootstrap
  runs, from one value picked from each unit's draws in unit order. The
  method is unchanged, but the picks come in a different order, so
  independent intervals differ slightly from 2.0.0 at the same seed.
- Each pair or subset is its coefficient's own result (a pair under Cohen's
  kappa is a `CohenKappaResult`, with its interval, draws, parts and
  profiles), or `NotComputed` with the reason. `pair_results` and
  `subset_results` replace `pairwise_values`, `subjects_per_pair`,
  `bootstrap_cis_per_pair` and `bootstrap_distributions_per_pair` (and the
  `subset_*` and `*_per_subset` fields). The container checks its units
  against its own settings and its mean.
- One rule for which pairs and subsets have a coefficient: at least two
  usable subjects (rated by at least two of its raters), and every rater
  rating at least one of them. A subset with an idle rater used to report
  the smaller subset's number; it is now `NotComputed`, and a bootstrap
  draw or jackknife value that leaves a rater idle counts as failed.
- Scott's pi is refused for subset permutation; it is a two-rater
  coefficient. Use pairs.
- `hypothesis_test()` takes no `method` argument; the method comes from
  `hypothesis_test_config`. The argument was declared but raised
  `TypeError` when passed.
- Constructors are verbs: `from_*` is now `build_from_*` on
  `BalanceProfile`, `AgreementProfile`, `PrevalenceBiasIndex`, `Weights`,
  `RatingsSemantics`, `CleanerConfig`, `FrameLayout`,
  `InsufficientDataPolicy` and `PermutationBootstrapMeanConfig` (14 in
  all). The old names are removed.
- `BalanceProfile` describes subjects only. `n_raters`, `n_raters_exact`,
  `n_per_rater`, `fill_rate` and `n_raters_display` are removed; the raters
  are in the new `RaterProfile`, as `result.rater_profile`. In `summary()`
  those keys move from `"balance"` to a new `"raters"` section.
- Results carry `rater_profile`, a `RaterProfile` built from ratings or
  `NotComputed` on the counts path. `PointEstimateResult` requires a
  `balance_profile`; `None` is refused. Code that builds results by hand
  must pass both.
- Pairwise and subset results carry `weights_type` and `weight_matrix`,
  checked against every pair or subset, and both are in `summary()`. Code
  that builds these results by hand must pass them.
- `plot_pairwise_permutation`, `plot_subset_sorted` and
  `plot_subset_strip` take no `rater_names` argument; names come from the
  result.
- `Ratings` is read-only: setting or deleting an attribute raises. Build a
  new `Ratings` to change the data.
- `DropReport` requires `passes` and refuses a report whose last pass
  dropped something.
- Printed coefficient names come from the result classes and use Greek
  symbols, e.g. `Fleiss' κ`, `Scott's π`, `Gwet's AC1`.

### Added

- `keep_draws` on pairwise and subset permutation configs, default `true`.
  `false` tosses each pair's or subset's draws once its interval is built
  and its share of the mean added, so memory holds one unit's draws at a
  time. Values and intervals are the same either way.
- `max_evaluations` on pairwise and subset permutation configs, default
  `GUARD_MAX_EVALUATIONS` (2,000,000, in `contracts`). The analysis counts
  the coefficient evaluations a run would make and refuses, before anything
  runs, a run above it. Raise it to run a larger analysis on purpose.
- `BootstrapCIResult` and `ParametricCIResult`: bounds plus `method_used`,
  `n_usable`, `degraded` and `summary()`.
- `recommended_resamples` — 250 for percentile, 1000 for BCa — and
  `below_recommended_resamples`, compared against the draws that survived.
- A `"ci"` key in `summary()`, holding the interval's `summary()`.
- A `README.md` in each source subpackage.
- `weights_file` in the semantics: a YAML file holding `names` and `matrix`,
  read from the semantics file's folder. The names must match the categories
  exactly, in the same order.
- `weight_matrix` on Fleiss, Brennan-Prediger, Krippendorff and Cohen
  results and in their `summary()`: the matrix used, or `None` when unweighted.
- `Weights.build_from_categories()`: the weights a semantics declares.
- Weighted SR1 examples in `example_data/SR1_OSF2018/`: ordered (linear)
  and custom weights, file and inline, with reference values.
- Tests run on GitHub on every push: Python 3.10 with the minimum supported
  dependencies, and 3.11–3.13 with the latest.
- `HypothesisTestResult` records `alternative`, `n_usable`, `n_at_or_above`
  and `n_at_or_below`, and refuses a p-value that does not follow from
  them. Permutations whose coefficient is undefined are skipped and
  counted.
- `CleanerConfig.to_dict()`, in the shape `build_from_dict` reads.
- `plot_bootstrap_distribution(result)`: the bootstrap draws with the point
  estimate and interval. For BCa it also draws the percentile interval for
  comparison and states z0 and a in words.
- `plot_null_distribution(test_result)`: a permutation test's shuffles,
  with the observed value, the shuffles counted toward p coloured, and the
  p-value's arithmetic.
- `balanced_data_only` on pairwise and subset permutation configs, default
  `false`: whether the whole panel must be balanced. `true` refuses an
  unbalanced panel before anything runs.
- `RaterProfile`: rater names, how many subjects each rated, and their
  overlap (`rater_overlap`, a `RaterSharedMatrix`), with `n_raters` and
  `fill_rate` derived. `RaterSharedMatrix.build_from_ratings()`.
- `RaterProfilePlotter` (`draw_overlap()`, `draw_counts()`) and
  `BalanceProfilePlotter` (`draw()`), each built from ratings or a result
  (`BalanceProfilePlotter` also from a nij matrix). See
  `visualizers/README.md`.
- `to_frame()` on pairwise and subset results: one row per pair or subset
  (raters, estimate, interval, `point_outside_interval`, method used,
  failed draws, subjects, reason if not computed), readable back from CSV.
- Everything an analysis hands back is importable from the top level:
  the nine result classes, the three permutation results, `CIResult`,
  `BootstrapCIResult`, `ParametricCIResult`, `HypothesisTestResult`,
  `AgreementParts`, the profiles (`BalanceProfile`, `RaterProfile`,
  `RaterSharedMatrix`, `AgreementProfile`, `PrevalenceBiasIndex`),
  `BalancedRatings` and `DropPass`. They used to need
  `interrater.intermediates...` paths.
- `COEFFICIENT`, `NAME` and `SYMBOL` on every result class, and
  `result_class_for(coefficient)`.
- Tests build their data through the cleaner (`tests/fixtures/through_cleaner.py`),
  and `test_scruffy.py` checks the cleaner against a damaged file's record
  of its damage.
- `example_data/Statistical_background/`: every table on
  `guide/statistical_background.md` as ratings, `generate_tables.py` to
  build them (seed 42 for the simulated ones), and `reproduce_page.py` to
  run interrater on them and check the page's numbers. A test runs both.

### Changed

- `ci_method="parametric_null"` warns twice, from the config and from the
  interval, and both say the width is scaled as though the estimate were zero.
- The resample-count notice no longer reads "B below 1000 recommended", which
  parsed as a recommendation to stay below 1000.
- Example reference values are recomputed at `random_state=42`, the package
  default, instead of 32.
- The cleaning report states the drop rule it applied, marks rare and
  unused categories on their own row, and reads "no rating: 0" when
  nothing is missing.
- The cleaning report's saved record (`summary()`, `to_yaml`) includes the
  cleaner config and the package version. The rendered report shows rated
  counts per rater, category labels, what each drop pass removed, and plain
  plurals.
- Pairwise and subset plots note in the legend that an independent mean's
  interval ignores the correlation between combinations sharing raters, so
  tends to be too narrow.
- A point estimate outside its own interval no longer raises a warning; with
  every pair a result, a run printed one per pair. The result says it itself:
  `point_outside_interval`, the same key in `summary()`, and
  `POINT OUTSIDE INTERVAL` in the printed form. Pairwise and subset tables
  show it on the pair's row, and `to_frame()` has a `point_outside_interval`
  column.
- Pairwise and subset tables, `to_frame()`, summaries and plots name raters
  by the names in the semantics instead of their positions.
- Pairwise and subset printouts state the weighting (`quadratic weights`,
  `unweighted`) for coefficients that have one.
- Cohen's, Conger's and Light's `summary()` include `balanced_data_only`, as
  the group configs' do.
- On unbalanced data, Gwet's AC1 and Brennan-Prediger print `unbalanced
  data: Gwet (2014) formula for missing ratings` instead of `approximation
  (unbalanced data)`: they compute Gwet's formula, as irrCAC does. Fleiss'
  kappa prints `approximation (unbalanced data: each subject weighted
  equally)`.
- `example_data/Fleiss1971/Fleiss1971_psychiatric_data_nij.txt` is
  removed; it duplicated the CSV, which is what the tests load.
- `guide/statistical_background.md`: the more-than-two-raters table shows
  theoretical and observed columns, the incomplete-data section ends with
  Krippendorff's alpha, and a closing section shows how to reproduce the
  page. `guide/statistical_background_numbers.py` is removed;
  `reproduce_page.py` replaces it.

### Fixed

- Analyzer, permutation and injector configs refuse unknown keys in
  `build_from_dict`, naming the class, the nearest match and the valid
  keys; before, only `build_from_yaml` checked, and a dict, a nested
  `config_of_coefficient` or `hypothesis_test`, or an injection step failed
  with Python's bare "unexpected keyword argument".
- A misspelt key is refused the same way everywhere: a `ValueError` naming
  the class, the nearest match and the valid keys. Analyzer, permutation and
  injector configs raised `TypeError`; the cleaner config, `frame_layout`,
  `insufficient_data_drops` and the categories had their own wording and no
  hint.
  `hydrate_injection_step` no longer removes `type` from the caller's dict.
- Semantics declaring `n_subjects` no longer fail when the cleaner drops
  subjects. `n_subjects` is checked against the file before any drop; the
  cleaned semantics now clears it whenever a subject was dropped, as it
  already did when a rater or category was. The report no longer counts
  that as a change of semantics.
- Subset permutation checks every k before running any: `subset_k: "all"`
  on 20 raters used to run k = 2, 3 and 4 in full before k = 5 hit the
  10,000-subset cap. The cap is now `GUARD_MAX_SUBSETS` in `contracts`
  (it was `MAX_SUBSETS` in `rater_combinations`).
- A subset with fewer than two measurable subjects holds `NotComputed`
  with the reason, rather than a tuple of NaNs.
- `hypothesis_test()` with `method="parametric_null"` raised `TypeError`
  for Fleiss' kappa, Scott's pi and Cohen's kappa.
- Custom weights raised `AttributeError` on every group coefficient.
- Unquoted numeric category names in YAML (`names: [1, 0, -1]`) crashed the
  cleaner. Numbers are now read as text; unquoted yes/no are refused with a
  hint to quote them.
- The README Quickstart was not valid Python, and one link was broken on
  PyPI.
- A permutation test on an undefined coefficient (NaN, e.g. every rating in
  one category) reported p = 0 and rejected the null. It is now refused with
  a message saying why.
- BCa's bias correction counted bootstrap draws equal to the point estimate
  as below it, which shifted intervals up. Ties now count half below and
  half above, as in `scipy.stats.bootstrap`. Ties are common on small
  discrete data: Brennan-Prediger tied the point in up to 12% of draws in
  the examples, and 12 example intervals changed, the largest from
  [0.745, 0.925] to [0.715, 0.910].
- Subset permutation checked `subset_k` against the raters before
  injection, so `"all"` skipped the injected raters and a k counting them
  was refused.
- The cleaning report's "no rating" total left out unknowns treated as
  empty while its per-rater lines counted them. One definition now, and
  the report refuses counts that do not add up.
- The cleaning report called categories with fewer than 10 ratings "not
  estimable"; they are estimable, just imprecise.
- The drop report gave each removed rater and subject its count before any
  dropping, not when it was removed, so a casualty of a cascade could appear
  to meet the minimum.
- The draws' mean and standard error in `summary()` (now `bootstrap_draws_mean`
  and `bootstrap_se`) were NaN if any draw was undefined. They are computed
  over the usable draws, and the standard error divides by n − 1.
- Pairwise and subset results said "bootstrap was not performed" when draws
  were not stored; they now say why (`draws not kept: keep_draws false`).
- A scale with more than 127 categories is refused when declared. It used
  to crash the cleaner with a numpy `OverflowError`.
- The mean's interval was not reproducible by default (its seed defaulted to
  `None`), and a result could report a different `ci_method` from the one its
  mean interval used.
- A permutation config with `ci_method: parametric_null` was accepted and
  failed once the analysis had started; it is refused when the config is
  built.
- A bootstrap draw of the mean over pairs or subsets that lost one of them
  (undefined in that resample) averaged the rest, a different quantity
  counted as an ordinary draw. It is now counted as failed, as for a single
  coefficient; the jackknife for BCa follows the same rule. Example values
  are unchanged.
- BCa crashed with inverted bounds when `1 - a(z0 + z)` went below zero
  (the point outside nearly all the draws, with a large acceleration). It
  now falls back to percentile, as it did when the quantile was infinite.
- `Ratings` checked category codes after casting to int8, so an
  out-of-range code could wrap into a valid one. Codes are checked first.
- `light_kappa` emitted a numpy "Mean of empty slice" warning when no pair
  was defined; it returns NaN quietly.
- `NijMatrix` refused unsigned integer arrays. Any integer type is
  accepted, and it keeps its own copy.

## [2.0.0] - 2026-10-11

Complete rewrite in object-oriented Python. This changelog begins at 2.1.0;
for what 2.0.0 contained, see
[What version 2 adds](https://djarenas.github.io/packages/interrater/roadmap/).

## [1.5]

Final release of [Inter-Rater v1](https://github.com/djarenas/Inter-Rater),
described in [arXiv:1809.05731](https://arxiv.org/abs/1809.05731) and archived
at [Zenodo](https://doi.org/10.5281/zenodo.1227660).
