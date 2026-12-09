# Injectors

Synthetic rater injection for sensitivity analysis. Add a fake rater to
your panel and see what happens to agreement.

Each injector takes a `Ratings` object and an `InjectorConfig`, generates
one or more synthetic rater columns, and returns a **new** `Ratings` with
those columns appended. The original data is never modified.

## The Spectrum

Injectors are ordered by how much real structure they preserve:

| Intuitive Name | Class                    | What It Simulates                                                                 |
|----------------|--------------------------|-----------------------------------------------------------------------------------|
| **Echo**       | `WithinSubjectInjector`  | Copies a real answer at each subject. Correlated with the panel, tunable noise.   |
| **Clone**      | `RaterBootstrapInjector` | Resamples from one or more real raters' columns. Copies biases, scrambles judgments.|
| **Chance**     | `PooledInjector`         | Draws from the global pool of all ratings. Right base rates, no subject signal.    |
| **Chance**     | `DistributionInjector`   | Draws from a fixed categorical distribution. Pure null model.                      |
| **Conformist** | `ExtremalInjector`       | Always picks the majority category at each subject. Goes with the crowd.           |
| **Dissenter**  | `ExtremalInjector`       | Picks the least common used category. Unpopular option someone did choose.         |
| **Contrarian** | `ExtremalInjector`       | Picks a category no one used. True contrarian. Falls back to dissenter if none.    |
| **Median**     | `ExtremalInjector`       | Picks the middle-prevalence category. Same as the dissenter unless three or more categories were used. |

The further down the table, the less the injected rater "knows" about
the real subjects. The extremal strategies are the exception: they see
every subject's ratings and follow a fixed rule. Their ties are broken at
random (seeded), so several injected raters can differ at a tied subject.

## Every subject is rated

An injected rater rates every subject, also on partially crossed data. The
panel's missing-data structure is not copied: an injected column has no
gaps.

## Contrarian vs Dissenter

The `"minority"` strategy picks the **least common category that was
actually used** at each subject. This is a dissenter who picks the least
popular choice. It is less a realistic rater than something to test with.
Ties are broken at random (seeded).

The `"contrarian"` strategy picks a category that **no one** used at
that subject (the zero-prevalence option). The true lowest prevalence
is zero, and only the contrarian goes there. When all categories were
used (no unused category available), the contrarian falls back to
minority behavior. It models a rater who misunderstood the task, e.g.
read the scale in reverse or worked from the wrong coding sheet, and so
lands where nobody else did.

## Config and Injector

Every injector has a paired config:

- **Config** validates its own fields (probabilities sum to 1, indices
  are non-negative, strategy is a valid string).
- **Injector** checks compatibility with the `Ratings` when the injector
  is built (rater indices in bounds, at least one rater left after
  `exclude_raters`, one prevalence per category).

Configs are frozen dataclasses. Injectors are stateless beyond their
`ratings`, `config` and position in a pipeline. Call `inject()` and get a
new `Ratings` back.

## Chaining

Injections can be chained. In an analysis, the steps are the config's
`injection` (one injector config or a list), applied in order before
anything is computed. Each step returns a new `Ratings`, and
injected raters are named `injected_rater0`, `injected_rater1`, etc.
When chaining, naming picks up where the previous injection left off,
so names never collide.

Seeds don't collide either. Each step's generator is seeded with the pair
`[random_state, step_position]`, the step's own seed and its place in the
pipeline (0, 1, 2, ...), which numpy mixes into one seed. Two steps given
the same `random_state` therefore produce different raters, and a whole
pipeline still reruns identically. Reordering steps changes the results,
since order is part of the pipeline. `random_state` must be an int; None
is refused, so every run can be reproduced.

A later step draws from every rater present when it runs, including
those injected by earlier steps. A pooled or bootstrap step after a
distribution step learns partly from the distribution step's raters.

## Registry

`registry.py` maps each YAML `type` (`distribution`, `within_subject`,
`pooled`, `rater_bootstrap`, `extremal`) to its config class and
injector class. `hydrate_injection_step` turns a YAML step into a
config (used by `AnalyzerConfig`); `get_injector_class` finds the
injector that runs a config (used by `Analyzer` and
`PermutationAnalysis`).

## Dependencies

- `data_objects`: `Ratings` (every injector)
- `semantics`: `RatingsSemantics` (rater_injector)
- `contracts`: `EMPTY`, `INDEX_DTYPE` (the injectors)
- `configs/`: the paired config classes
- Outside the package: numpy
