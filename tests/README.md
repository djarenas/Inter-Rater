# Tests

2870 tests across nine packages and three top-level files, run with `pytest tests/`.

Every count in this file is a **collected** count -- what `pytest` prints, not
what you get by counting `def test_` in the source. The two differ because
`@pytest.mark.parametrize` runs one function once per input and pytest counts
each run separately; right now 2112 functions expand to 2870 collected tests.
Collected is the number used throughout because it is the number you can check
in one command, so it cannot drift unnoticed:

```
pytest tests/ --co -q | tail -1
```

The test suite is organised bottom-up: lower layers are tested first so that
any failure points at the layer that broke, not at something that depends on it.
`test_example_data/` comes last because it is the only package that tests
everything at once.


## test_semantics/ (122 tests)

Tests for the semantic metadata layer: categories and ratings semantics.
Built bottom-up along the dependency chain:

    Categories (ABC) -> UnorderedCategories / OrderedCategories / WeightedCategories
    RatingsSemantics

| File | What it tests | Tests |
|------|---------------|-------|
| test_categories.py | CategoriesBaseValidation (min names, empty, duplicates, unknown label), UnorderedCategories (construction, n_categories, index_of, label_for, to_dict round-trip, equality), OrderedCategories (quadratic/linear, invalid weighting, weight matrix properties, to_dict, equality), WeightedCategories (construction, wrong shape, not symmetric, diagonal not one, out of range, to_dict, equality), build_categories factory (dispatches unordered/ordered/weighted), category names are text, names must be a list (a string refused with "Did you mean"), weights file, read-only (attributes, labels and weights cannot be changed) | 80 |
| test_ratings_semantics.py | Construction (from names, from count, properties, n_subjects, unique_subjects), type guards (string/bool raters, non-string names, non-categories, bool n_subjects, non-bool unique_subjects), validation (min raters, duplicates, blanks, n_subjects floor), public API (index_of_rater, to_dict/build_from_dict round-trip, build_from_dict missing keys), unknown keys, equality, read-only | 42 |
| conftest.py | Shared fixtures: UnorderedCategories (K=2), RatingsSemantics instances | -- |


## test_data_objects/ (46 tests)

Tests for the validated data-object chain that sits between raw data and
the agreement functions.

Each layer is tested for construction, type guards, validation rejects, public
API, and equality. The two frozen datasets in conftest (SIMPLE and GAPPY) are
small enough that every property can be verified by counting on fingers.

| File | What it tests | Tests |
|------|---------------|-------|
| test_ratings.py | Construction (subject IDs, properties, dtype cast, frozen arrays), validation (dtype, shape, semantics mismatch, value range), subject ID validation (length, duplicates, unique flag), presence checks (idle rater, unrated subject), check methods (balance, crossing, pairing), to_nij_matrix, equality | 46 |
| conftest.py | Shared fixtures: SIMPLE (3x2, fully crossed) and GAPPY (4x3, with empties) datasets, category objects, semantics, Ratings instances | -- |


## test_cleaners/ (167 tests)

Tests for the configuration objects and the cleaning pipeline that turns a
messy DataFrame into a validated Ratings with a CleaningReport receipt.

Built bottom-up: FrameLayout and InsufficientDataPolicy first (they are
delegates of CleanerConfig), then CleanerConfig, then the full
RatingsCleaner pipeline.

| File | What it tests | Tests |
|------|---------------|-------|
| test_scruffy.py | The cleaner on deliberately damaged ratings (`fixtures/scruffy_ratings_generator.py`: wrong case, stray spaces, shorthand, unknown strings), checked against the generator's own record of the damage | 11 |
| test_cleaners.py | FrameLayout (defaults, validation, build_from_dict, equality), InsufficientDataPolicy (defaults, validation, bool trap, below-floor, invalid method, build_from_dict, equality), CleanerConfig (defaults, validation, type guards, empty key, double-claim, build_from_dict flat/nested, YAML, equality, repr), RatingsCleaner (type guards, happy path, config vs semantics, column matching, encoding, unused categories, drops, report), rare_threshold (default, validation, round trip, equality, used by the report, data unchanged), missing_values must be a list, lookalike characters named in unknown values, a value_map key that shadows a category, drops that leave nothing, error prefix (each config names itself; build_from_dict chains) | 156 |
| conftest.py | Shared fixtures: UnorderedCategories (K=2), RatingsSemantics (ann, bob), CLEAN_DF (4x2 no problems), MESSY_DF (4x2 with null/missing/typo), default CleanerConfig | -- |


## test_intermediates/ (802 tests)

Tests for the intermediates layer: estimator parts, data profiles, utility
functions, and the full analysis-result hierarchy. One test file per
sub-package, not one per class, so each file covers multiple classes in
bottom-up order.

Built bottom-up along the dependency chain:

    NijMatrix -> Weights -> EstimatorInput
    BalanceProfile -> RaterSharedMatrix
    CIResult -> BootstrapCIResult / ParametricCIResult
    PointEstimateResult -> 8 coefficient results
    PermutationResult -> PairwisePermutationResult -> SubsetPermutationResult -> MultiKSubsetResult
    HypothesisTestResult -> NormalTheoryTestResult / SimulatedNullTestResult -> one leaf per tester

**The `ci_results` sub-package has no test file of its own in this package.**
`CIResult` and its two subclasses are exercised where they are produced:
`BootstrapCIResult` in `test_analyzers/test_ci_methods.py`, which is the only
thing that builds one, and `ParametricCIResult` in
`test_analyzers/test_analyzer_classes.py`, which owns its two warnings. They
appear here only as inputs, built by the `_ci()` helper at the top of
`test_analysis_results.py`.

| File | What it tests | Tests |
|------|---------------|-------|
| test_estimator_parts.py | NijMatrix (construction, validation, properties, build_from_dataframe, equality, error prefix), Weights (identity/linear/quadratic/custom, validation, equality, error prefix), EstimatorInput (construction, validation, properties, subsetting, equality, error prefix) | 109 |
| test_data_profiles.py | BalanceProfile (n_per_subject validation and own copy; is_balanced, subject_counts and raters_per_subject derived from it, so they cannot be passed or disagree; max_raters_per_subject, summary, equality, a short repr, error prefix), RaterSharedMatrix (shape, values, symmetry, self-counts, equality, error prefix), RaterProfile (names, integer counts within the subjects, overlap diagonal, fill rate derived, build_from_ratings, summary, equality) | 74 |
| test_agreement_parts.py | AgreementParts: observed and chance terms rebuild the coefficient, agreement vs disagreement kinds, validation | 19 |
| test_agreement_profile.py | AgreementProfile: prevalence equals the p_j the chance terms use, per-category agreement, per-rater marginals | 18 |
| test_prevalence_bias_index.py | PrevalenceBiasIndex (Byrt, Bishop and Carlin 1993): the four cells, prevalence and bias indices, positive category and rater order | 11 |
| test_not_computed.py | NotComputed: carries a reason, no truth value, repr, equality | 8 |
| test_analysis_results.py | PanelResult checks on point results (no weighted form, matrix rule, parametric null), PointEstimateResult (construction, validation including random_state (None exactly for a parametric interval), point_outside_interval, __str__, summary), PermutationResult (construction, inheritance, validation, parents checked first, summary, error prefix), PairwisePermutationResult (construction, validation including each pair's seed, accessor, __str__, summary), SubsetPermutationResult (construction, validation, accessor, __str__, summary), MultiKSubsetResult (construction, validation, container protocol, __str__, summary), FleissKappaResult, ScottPiResult, GwetAC1Result, BrennanPredigerResult, KrippendorffAlphaResult (balance required, ci_method sets, is_exact logic), CohenKappaResult (weights_type validation), CongerKappaResult (always unweighted), LightKappaResult (n_pairs = C(n,2), pairs keyed by position), IndividualMarginalResult (Light included), agreement profile names the rater profile's raters, error prefixes for all, numbers from numpy (accepted wherever a Python number is, bool still refused, summary() gives plain floats), BootstrapCIResult.notes() (fallback, method never ran, failed draws, same phrases as the printed form), Krippendorff's data line says subjects are resampled, not pairs, chance model (each class declares a known one, the base none, both kinds of summary() carry it) | 469 |
| test_hypothesis_test_results.py | HypothesisTestResult and its branches, one leaf per tester: the leaves match the configs, abstract classes refused, NaN point refused (numpy too), reject agrees with p, z and p follow from the SE and null mean (normal theory), counts fit the draws and p follows from them (simulated null), == and repr leave the draws out, __str__ (H₀, p, tester method, decision), summary, null_reference, probabilities read-only | 94 |
| conftest.py | Shared fixtures: BALANCED_NIJ (4x3x3, all rows sum to 3), UNBALANCED_NIJ (4x2, variable row sums), SIMPLE_INDEX (2x3, for index-based tests), SIMPLE_SHARED (3x3 symmetric, for shared-matrix tests) | -- |


## test_injectors/ (154 tests)

Tests for the injection pipeline: configs and injectors that add synthetic
raters to a Ratings object for sensitivity analysis.

Built bottom-up: InjectorConfig and its subtypes first, then the injector
classes that use them.

| File | What it tests | Tests |
|------|---------------|-------|
| test_injector_configs.py | InjectorConfig (defaults, validation, build_from_dict, build_from_yaml, summary), DistributionInjectorConfig (prevalences validation, uniform/custom modes), WithinSubjectInjectorConfig (noise_rate validation), build_from_dict leaves the caller's dict | 85 |
| test_injectors.py | RaterInjector (input validation, name building, inject output shape/columns/subject IDs), DistributionInjector (config type, prevalences mismatch, uniform/custom generation, reproducibility), WithinSubjectInjector (config type, pure copy, unanimous rows, noise fallback, reproducibility) | 69 |
| conftest.py | Shared fixtures: simple Ratings, category objects, injector configs | -- |


## test_reports/ (109 tests)

Tests for the reporting layer: structured reports that describe what happened
during cleaning and analysis.

| File | What it tests | Tests |
|------|---------------|-------|
| test_reports.py | DropPass (construction, dropped_nothing logic, frozen), DropReport (defaults, properties, summary, render variants), MatchingReport (n_missing, category counts, render), CleaningReport (construction, shape tracking, survived, semantics_changed, render) | 109 |
| conftest.py | Shared fixtures: DropPass instances, MatchingReport instances | -- |


## test_analyzers/ (1116 tests)

Tests for the analyzer layer: the classes that wire agreement functions,
CI methods, bootstrap loops, and hypothesis tests into a single `estimate()`
call. Built bottom-up along the inheritance tree:

    Analyzer (ABC)
    ├── GroupAnalyzer (ABC)
    │   ├── FleissKappaAnalyzer (weighted form)
    │   ├── BrennanPredigerAnalyzer (weighted form)
    │   ├── KrippendorffAlphaAnalyzer (weighted form)
    │   ├── GwetAC1Analyzer (weighted form, AC2)
    │   └── ScottPiAnalyzer
    └── IndividualMarginalAnalyzer (ABC)
        ├── CohenKappaAnalyzer (weighted form)
        ├── CongerKappaAnalyzer
        └── LightKappaAnalyzer

| File | What it tests | Tests |
|------|---------------|-------|
| test_configs.py | AnalyzerConfig (defaults, custom, CI methods, random_state (None refused), frozen, validation, error prefix, summary, build_from_dict), the hypothesis test inside a coefficient's config (built for its coefficient, default tester_method, error chain, old keys refused, another coefficient's test refused, refused without a coefficient, summary), GroupCoefficientConfig (defaults, type guards, error prefix), FleissKappaConfig / ScottPiConfig / GwetAC1Config / BrennanPredigerConfig / KrippendorffAlphaConfig (defaults, parametric_null accepted or rejected per coefficient, parametric_null warning, error prefix), IndividualMarginalConfig (defaults, validation, error prefix), CohenKappaConfig / CongerKappaConfig / LightKappaConfig (defaults, parametric_null, auto-correction, error prefix), PermutationBootstrapMeanConfig (methods, validation, error prefix), PermutationConfig / PairwisePermutationConfig / SubsetPermutationConfig (construction, validation, build_from_dict, cross-validation, error prefix) | 201 |
| test_hypothesis_test_configs.py | HypothesisTestConfig and its leaves: every leaf registered, build_from_dict picks the leaf (default within_rater_shuffle), abstract classes refused, a leaf without SUPPORTED_COEFFICIENTS refused, old method and scheme keys refused, unknown keys with a suggestion (a misspelled tester_method too), alternative and alpha, coefficients each leaf supports (parametric null: Fleiss, Scott, Cohen), draw settings refused with a reason (parametric null, bootstrap Wald), draw count and seed, probabilities (required, positive, sum to 1, read-only), summary, YAML | 118 |
| test_hypothesis_testers.py | HypothesisTester and its leaves: every leaf registered and matching the configs, build picks the leaf, config and coefficient checked, abstract classes refused, NaN point refused, H₀ says "= 0" exactly where the null makes the coefficient 0, weights named; parametric null (published variance, Fleiss bias as the null mean, unbalanced and weighted data refused, weighted Cohen accepted); bootstrap Wald (SE from the interval's draws, computed once, refused without draws); simulated null (draws, counts and ties, seed, null mean near 0 where 0); fixed probabilities (categories checked, AC1 not 0 under skewed guessing); Monte Carlo draws (empty cells kept, reproducible, probabilities used, bad input refused) | 99 |
| test_agreement_functions.py | Fleiss' kappa (observed agreement, category proportions, chance, kappa value, unweighted/linear/quadratic weights, NijMatrix/EstimatorInput paths), Krippendorff's alpha, Cohen's kappa, Brennan-Prediger, Scott's pi, Gwet's AC1, Conger's kappa, Light's kappa (point estimates against hand-computed expected values from Fleiss 1971, Light 1971 Figure 6 and 2-rater datasets) | 127 |
| test_analyzer_classes.py | Error prefixes (all 8 leaf analyzers), simulated-null tests record tester method and seed (all 8), parametric results name their variance, Scott refuses an injected third rater, class hierarchy (parent class and `_ACCEPTS_WEIGHTS`), config type validation (wrong config rejected for each analyzer), no counts constructor on any analyzer, rater constraints (2-rater enforcement for Scott's/Cohen), hypothesis test guards, smoke estimates (point estimate + CI for all 8), balance profile propagation, CI method in result, seed in result and printout, ParametricCIResult disclosure (config warning, construction warning, validation-before-warning, bootstrap path stays silent) and its method fields (CIResult's method checks) | 260 |
| test_ci_methods.py | Error prefixes, percentile_ci (normal, edge alpha, sorted, empty, scalar), compute_acceleration (formula, sign, degenerate input, noise gate), bca_ci (normal, edge cases, jackknife required, fallback to percentile and its disclosure), the bootstrap intervals check themselves (counts, percentile and BCa bounds, z0, acceleration, empty, abstract parent), TestEfronLawSchool (reproduces the published acceleration, z0, and central 90% interval from Efron & Tibshirani 1986 Example 3), cross-method consistency | 71 |
| test_permutation_analysis.py | PermutationAnalysis (construction, validation, weights, _compute_ci, all 7 estimators), PairwisePermutationAnalysis (construction, observed values, per-pair bootstrap, mean bootstrap correlated/independent, result fields, Fleiss 1971 15-pair), SubsetPermutationAnalysis (construction, observed values, measurable pool per subset, per-subset bootstrap, mean bootstrap, result fields, distribution threshold), MultiKSubsetResult (construction, validation, container API, __str__, summary) | 131 |
| test_resampling_functions.py | subject_bootstrap (count, shape, rows-from-original, K and weights kept, reproducibility, seeds), subject_jackknife (count, shape, leave-one-out, K and weights kept), within_rater_shuffle / within_subject_shuffle / pool_and_redistribute (count, shape, multiset preservation, missing values, reproducibility, changes data, None seed refused), True refused as a count | 68 |
| test_shared_subjects.py | A point and its interval describe the same subjects: pairs and subsets resample the pool they were computed on (the measurable pool), on balanced and partially crossed data | 12 |
| test_variance_functions.py | fleiss_null_variance (K=2 equal/skewed, K=3 uniform, hand-computed, validation), cohen_null_variance unweighted/weighted (symmetric, asymmetric, identity=None, positive, validation), cross-consistency (Fleiss=Cohen for 2-rater identical marginals) | 29 |
| conftest.py | Shared fixtures: Fleiss 1971 (NijMatrix + expanded Ratings), 2-rater (10x2, K=2), 3-rater (10x3, K=2), expected-value dicts, minimal configs for all 8 coefficients, PairwisePermutationConfig instances | -- |


## test_example_data/ (157 tests)

Integration tests. Every other package tests one layer with data built for the
purpose; this package loads the datasets shipped in `example_data/` and runs
the whole stack on them, from YAML through the cleaner to a point estimate and
an interval. A failure here means the layers do not fit together, even when
each one passes its own tests.

Both construction pathways are exercised:

    YAML -> RatingsSemantics / CleanerConfig -> RatingsCleaner -> Ratings
    csv/txt -> DataFrame -> ndarray -> NijMatrix

**Resample counts here are the published floors, not the fastest numbers that
pass.** 250 for percentile intervals, 1000 for BCa (Efron & Tibshirani 1986,
§9 p. 72). An integration test that reports an interval should report an
interval the package itself would call adequate. The whole package runs in
about five seconds, which is close to half the suite's total runtime and still
a price worth paying. Raising B is the cheap part: BCa's cost is dominated by
the jackknife, one estimator call per subject regardless of B.

Which datasets carry published reference values, and what each test checks
against them, is in `test_example_data/README.md`. The datasets themselves,
with their provenance and shapes, are in `example_data/README.md`.

| File | What it tests | Tests |
|------|---------------|-------|
| test_reference_data.py | Published values: Fleiss 1971 Table 1 (TestFleiss1971), Gwet's 3x3 continuous example (TestGwetCont3x3), a 2-rater synthetic set (TestSynthetic2Rater), Krippendorff's 2011 worked example (TestKrippendorff2011: nominal 0.743, interval 0.849 through quadratic weights), and a BCa run end-to-end through an analyzer (TestBcaEndToEnd) | 14 |
| test_research_data.py | The six research datasets -- SR1 prelim, SR1 main, SR2, SR3, SR4, SR5 -- on real partially crossed data: point estimates, intervals, and the balance profile each one produces | 10 |
| test_weighted.py | Weighted coefficients on SR1 prelim, Gwet cont3x3, and the synthetic 2-rater set: linear and quadratic weights through the full pathway, and Gwet's AC2 against irrCAC | 20 |
| test_pairwise_permutation.py | PairwisePermutationAnalysis on SR1 prelim: per-pair point estimates, per-pair intervals, and the mean bootstrap | 4 |
| test_subset_permutation.py | SubsetPermutationAnalysis on SR1 main at k=3 and k=2, including the regression that pins subset bootstrapping to the measurable pool rather than to complete cases | 5 |
| test_missing_structure.py | The three shuffles on SR1 main's partially crossed design (half the cells empty): every draw keeps the empty cells in place, and each shuffle keeps what it promises -- each reviewer's answer mix, each abstract's answers, or the overall mix | 5 |
| test_example_configs.py | Every YAML shipped in `example_data/` loads with the current code, one test per file, found by globbing, subfolders included | 66 |
| test_statistical_background.py | `example_data/Statistical_background/`: the committed tables reproduce, interrater gives the statistical background page's numbers, and a wrong page value fails | 3 |
| test_made_up_ratings.py | `example_data/made_up_ratings.py`: counts come back exactly, names and ids are kept, short rows get empty slots, a subject rated once is refused | 4 |
| test_synthetic_with_drops.py | `example_data/Synthetic_with_drops/`: the cleaner drops eve and three abstracts in pass 1, fay and one abstract in pass 2, gil and one abstract in pass 3, and nothing in pass 4; what each casualty held; the 25 x 5 kept; and the printed report in `reports/README.md` is this run's, verbatim | 6 |
| test_external_validation.py | The package against irrCAC, irr, statsmodels, scikit-learn and krippendorff: recomputes the package's values and checks them against `analyses/external_validation/results.csv`, and checks that the saved data files still match cleaning | 20 |
| conftest.py | 10 dataset fixtures (the Fleiss 1971 counts, the Ratings built from them, 8 ratings), the loader for `example_data/made_up_ratings.py`, 8 single-coefficient configs at 250 resamples, and builders for the subset, pairwise, weighted, unbalanced and BCa configs | -- |
| README.md | Which datasets are validated against which source, and what each test asserts | -- |


## test_visualizers/ (89 tests)

Tests for the plots, on the Agg backend. Each test reads the figure back
(legend labels, tick labels, bar heights, captions) and checks that it states
the facts of the result or profile it was drawn from: what the plot says, not
how it looks.

| File | What it tests | Tests |
|------|---------------|-------|
| test_plot_bootstrap_distribution.py | Draws, point and interval drawn; for BCa also the percentile interval and z0 and a in words; one bar per value on discrete data | 12 |
| test_hypothesis_test_plotter.py | Every tester draws; the title is the result's H₀; the box gives p with its arithmetic (draws) or z (z-tests), and p < 0.0001 rather than 0.0000; the red draws are exactly those counted toward p; observed value and null mean in the legend; bins only for draws | 27 |
| test_plot_permutation.py | Pairwise and subset plots: the legend says the independent mean's interval ignores the correlation between combinations sharing raters, wherever it is drawn | 10 |
| test_rater_profile_plotter.py | draw_overlap (shared counts, white diagonal outside the colouring, thin-pair label) and draw_counts (subjects per rater), built from ratings or a result | 17 |
| test_balance_profile_plotter.py | One bar per rater count from fewest to most, built from ratings or a result | 9 |
| test_agreement_profile_plotter.py | draw_rater_marginals (each rater's shares, by category) and draw_specific_agreement (prevalence and specific agreement, values written, n/a for an unused category); with two raters, specific agreement equals p_pos and p_neg of Byrt, Bishop & Carlin (1993, p. 428); built from ratings or a coefficient's result, a permutation result refused | 14 |


## test_exports.py (7 tests)

At the top of `tests/`, because it tests the package as a whole: every name
in `interrater.__all__` imports, once; what an analysis hands back
(results, intervals, tests, profiles, reports) is not at the top level but
imports from its subpackage, while `NotComputed` is at the top; neither
`import interrater` nor `from interrater import *` loads matplotlib; and
the plotting names, left out of `__all__`, still import by name.


## test_dataclasses_keyword_only.py (90 tests)

At the top, because it covers the whole package: every dataclass in
`interrater` (89 of them) takes keyword arguments only, one test each, so a
new class written without `kw_only=True` fails. One more test checks that the
walk found them, so an empty walk cannot pass.


## test_unknown_keys.py (11 tests)

Also at the top, because it crosses packages: a misspelt key in an analyzer,
permutation, hypothesis-test, injector or cleaner config, in a semantics or
in its categories is refused the same way. A ValueError naming the class,
the nearest valid key and every valid key.


## fixtures/ (test-only data, no tests of its own)

Data that is **not** a ratings dataset and therefore does not belong in
`example_data/`, which a user is meant to be able to load and run an analyzer
on. These files exist to pin a specific piece of arithmetic.

| File | What it is | Used by |
|------|------------|---------|
| efron1986_lawschool_data.csv | 15 law schools, LSAT score and GPA. Efron & Tibshirani (1986) Fig. 1, p. 55. No raters, no categories, no coefficient -- the statistic is a Pearson correlation | test_analyzers/test_ci_methods.py (TestEfronLawSchool) |
| efron1986_lawschool_expected.yaml | The paper's published values: point 0.776, z0 -0.0927, acceleration -0.0817, central 90% interval [0.43, 0.92], and the fifteen empirical influence values it computed the acceleration from. Records the two traps in reproducing it -- the interval is central 90% (alpha = 0.10), and the published acceleration comes from the infinitesimal jackknife, where this package's delete-one form gives -0.0757 | test_analyzers/test_ci_methods.py (TestEfronLawSchool) |
| scruffy_ratings_generator.py | A generator for deliberately damaged ratings, with every corruption recorded so a cleaner can be checked against an answer known in advance | test_cleaners/test_scruffy.py |
| scruffy_ratings_example.csv | One 40x5 output of that generator, checked in so the file can be read without running the generator | -- |
| scruffy_cleaner_config.yaml | A config permissive enough to clean that file all the way through. The same file raises under the strict defaults, which is the point of the fixture: what is fatal is decided by the config, not by the data | test_cleaners/test_scruffy.py |
| from_counts.py | `ratings_from_counts(counts, category_names=None)`: Ratings whose per-subject counts are the given table, with made-up rater slots. Built by hand, since the cleaner's minimum per rater would drop the last slots of unbalanced counts | test_intermediates/ |
| through_cleaner.py | `clean_ratings(category_index, semantics, subject_ids=None)`: builds test Ratings the way users get them, by writing the codes as a labelled table and running it through `RatingsCleaner`. Fails if the cleaner would change anything. Importable as `fixtures.through_cleaner` because `pyproject.toml` puts `tests/` on pytest's path | most test files outside test_data_objects/ |

`test_cleaners/test_scruffy.py` runs the generator and the config end to
end: it checks the cleaner's report and output against the recorded damage,
then takes the cleaned ratings to a coefficient. `scruffy_ratings_example.csv`
is still read by nothing; it is there so the damage can be seen without
running the generator.


## Datasets

Small fixtures defined inline or in a conftest. The datasets loaded from disk
by `test_example_data/` are documented in `example_data/README.md`, with
shapes, provenance and reference values, and are not repeated here.

| Name | Shape | Raters | K | Structure | Used in |
|------|-------|--------|---|-----------|---------|
| Fleiss 1971 Table 1 | 30 x 6 | 6 | 5 | NijMatrix | test_analyzers |
| Fleiss 1971 (expanded) | 30 x 6 | 6 | 5 | category_index expanded from NijMatrix | test_analyzers |
| TWO_RATER_INDEX | 10 x 2 | 2 | 2 | category_index, hand-computed expected values | test_analyzers |
| THREE_RATER_INDEX | 10 x 3 | 3 | 2 | category_index, multi-rater individual tests | test_analyzers |
| Inline 2-rater K=3 | 8 x 2 | 2 | 3 | category_index, near/far misses for weighted Cohen | test_analyzers (inline) |
| MISSING_DATA | 5 x 3 | 3 | 2 | category_index with -1 missing entries | test_analyzers (inline) |
| SIMPLE | 3 x 2 | 2 (positional) | 2 | Fully crossed, no empties | test_data_objects |
| GAPPY | 4 x 3 | 3 (ann, bob, cara) | 2 | Empties, unbalanced | test_data_objects |
| CLEAN_DF | 4 x 2 | 2 (ann, bob) | 2 | DataFrame, no problems | test_cleaners |
| MESSY_DF | 4 x 2 | 2 (ann, bob) | 2 | DataFrame, null + missing + typo | test_cleaners |
| BALANCED_NIJ | 4 x 3 | 3 | 3 | NijMatrix, every row sums to 3 | test_intermediates |
| UNBALANCED_NIJ | 4 x 2 | variable | 2 | NijMatrix, variable row sums | test_intermediates |
| SIMPLE_INDEX | 2 x 3 | 3 | 3 | Minimal NijMatrix for index tests | test_intermediates |
| SIMPLE_SHARED | 3 x 3 | 3 | -- | Symmetric matrix for RaterSharedMatrix | test_intermediates |


## Conventions

- **Tolerance**: 1e-12 for deterministic computations. Bootstrap tests check
  structure (shape, keys, type) and determinism (same seed = same output), not
  statistical properties.
- **Expected values**: exact fractions (13/33, not 0.393939) where possible, so
  rounding drift shows up as a failure rather than hiding inside a tolerance.
- **Frozen arrays**: module-level constants in conftest, copied into fixtures so
  no test can mutate what another test sees.
- **Error prefix**: every validation error names the concrete class the caller
  asked for (a subclass of `Ratings` says its own name, not `Ratings`), and the tests
  verify this.
- **One file per sub-package**: test_intermediates/ groups tests by sub-package
  (estimator_parts, data_profiles, analysis_results) rather than one file per
  class, keeping the file count manageable as the class count grows.
- **A clean run is silent.** The suite emits no warnings. Two things in the
  package warn on purpose -- a config built with `ci_method="parametric_null"`,
  and the `ParametricCIResult` it produces -- and the tests that own those
  warnings assert them with `pytest.warns`. Anywhere else such an object is
  only scaffolding, the warning is suppressed inside a `warnings.catch_warnings()`
  block scoped to the lines that build it, never with a global filter in
  `pyproject.toml`. A global filter would also hide the next warning worth
  seeing.
