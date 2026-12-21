# interrater

[![Tests](https://github.com/djarenas/Inter-Rater/actions/workflows/tests.yml/badge.svg?branch=master)](https://github.com/djarenas/Inter-Rater/actions/workflows/tests.yml)
[![PyPI](https://img.shields.io/pypi/v/interrater)](https://pypi.org/project/interrater/)
[![Python](https://img.shields.io/pypi/pyversions/interrater)](https://pypi.org/project/interrater/)
[![License: GPL-3.0-or-later](https://img.shields.io/badge/license-GPL--3.0--or--later-blue)](https://github.com/djarenas/Inter-Rater/blob/master/LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.3630831.svg)](https://doi.org/10.5281/zenodo.3630831)

Agreement between raters, for any rating task where there is no ground
truth to check against. For example: systematic review screening, content
coding, annotation quality, evaluation panels.

- **Install:** `pip install interrater` · [PyPI: interrater](https://pypi.org/project/interrater/)
- **Source:** [GitHub: interrater](https://github.com/djarenas/Inter-Rater)
- **Paper:** [arXiv:1809.05731](https://arxiv.org/abs/1809.05731) (describes the original version)

Version 2 is a complete rewrite in object-oriented Python; see
[What version 2 adds](https://djarenas.github.io/packages/interrater/roadmap/).

## Is this package good for you?

If you are looking for a kappa you can defend later, one that arrives with a
pipeline you can re-run from config files, result files that carry the details
behind it, and plots you can produce directly from those results, this package
is for you.

Several good libraries compute a kappa in a few lines: irr and irrCAC in R;
statsmodels, scikit-learn and krippendorff in Python. What is harder to
find is a reproducible pipeline, a record of each run, and a check that the
number means what you think it means.

Exact Fleiss' kappa, for example, assumes every subject was rated the same
number of times; if yours were not, the formula does not apply, but a
function may still run without saying so. When not every rater rated every
subject, a pairwise coefficient rests only on the subjects both raters
rated, and a pair sharing eight subjects gives a valid but imprecise
number. Whether a category nobody chose is counted changes Brennan-Prediger
(the same as Bennett's S) and Gwet's AC1, whose chance terms count
categories, and leaves kappa untouched.

Cleaning raises its own questions. A rating you did not expect ('0' instead
of 'o') has to be handled somehow, and a script's handling is hard to
reproduce and archive. A bootstrap interval may rest on fewer draws than
were asked for, because some failed, and it should say how many. With more
than two raters you may want to know whether one rater or pair disagrees
with the rest, and dropping a rater who quit halfway changes what your data
describes.

`interrater` checks these rather than assuming them. Every analysis runs
through one pipeline: a cleaner that declares its decisions in a config
file and reports what it did, a validated data object that cannot exist
in an invalid state, and analyzers that refuse data their coefficient
does not apply to.

There is no shortcut that takes a bare array and returns a coefficient,
because a shortcut is where those checks are lost. If you want the
two-line version, other packages do it well.

## Install

```bash
pip install interrater
```

Python 3.10 or later. Depends on numpy, scipy, pandas, pyyaml and matplotlib.

Results print Greek letters such as κ. On Windows, if printing fails with
`UnicodeEncodeError`, set the environment variable `PYTHONUTF8=1`.

## Quickstart

An analysis needs three things: your ratings, a declaration of what they mean,
and a declaration of how to read them. The second and third are files rather
than arguments, so that a reviewer can be shown them.

This example runs on data that ships with the repository: the preliminary
screening round of a real systematic review, 199 abstracts rated by four
reviewers. Clone the repository, or copy
[`example_data/SR1_OSF2018/`](https://github.com/djarenas/Inter-Rater/tree/master/example_data/SR1_OSF2018/),
and run it as it stands.

`SR1_prelim_semantics.yaml` declares who rated and what the categories mean:

```yaml
raters: 4
categories:
    kind: unordered
    names: ['1', '0', '-1']      # include / uncertain / exclude
n_subjects: 199                  # asserted, not assumed
unique_subjects: true
```

`SR1_prelim_cleaner_config.yaml` declares how to read the file and what to do
with the mess in it:

```yaml
frame_layout:
    use_column_names: true
    subject_id_col: "(internal) id"
case_sensitive: false
strip_whitespace: true
missing_values: ['o']            # this rater did not rate this abstract
value_map: {}                    # nothing needs repairing
unknown_policy: 'error'          # an unexpected string stops the run
unused_categories: 'error'
insufficient_data_drops:
    min_ratings_per_rater:   2
    min_ratings_per_subject: 2
```

Then:

```python
from pathlib import Path
import pandas as pd
from interrater import (
    RatingsSemantics, CleanerConfig, RatingsCleaner,
    FleissKappaAnalyzer, FleissKappaConfig,
)

# Download example_data/ from GitHub first (link above),
# and change this path to where you saved it.
data = Path("example_data/SR1_OSF2018")

semantics      = RatingsSemantics.build_from_yaml(data / "SR1_prelim_semantics.yaml")
cleaner_config = CleanerConfig.build_from_yaml(data / "SR1_prelim_cleaner_config.yaml")

frame   = pd.read_csv(data / "SR1_prelim_data.csv", dtype=str)
cleaner = RatingsCleaner(frame, semantics, config=cleaner_config)
ratings = cleaner.ratings          # validated; cannot exist in an invalid state

print(cleaner.report.render())     # what cleaning did, before any statistics

config = FleissKappaConfig.build_from_yaml(data / "SR1_prelim_analyzer_config.yaml")
result = FleissKappaAnalyzer(ratings, config).estimate()
print(f"Fleiss' kappa = {result.point_estimate:.3f}  95% CI "
      f"[{result.confidence_interval.lower:.3f}, {result.confidence_interval.upper:.3f}]")
```

```
CleaningReport
    in         : 199 rows x 5 columns
    out        : 199 subjects x 4 raters (100.0% of rows kept)

Matching
    cells      : 796
    no rating  : 0
    matched    : 'o' 0

Drops
    rule       : at least 2 ratings per rater and 2 per subject
    no raters or subjects dropped

Categories (cleaned data: 796 ratings)
    share      : 1 13%, 0 4%, -1 83%
Fleiss' kappa = 0.493  95% CI [0.383, 0.606]
```

Before any coefficient appears, the report says that all 199 rows
survived, no cell was missing, and 83% of ratings were "exclude". Under
skew that heavy, Fleiss' kappa is held down by its own chance term, which
is why the same data gives 0.828 under Gwet's AC1.

It is more ceremony than a one-line kappa, and that is the trade this package
makes deliberately. [Why objects?](https://djarenas.github.io/packages/interrater/why_objects/)

### Then

Every pair of reviewers, with a correlated bootstrap of their mean:

```python
from interrater import PairwisePermutationAnalysis, PairwisePermutationConfig

pairwise_config = PairwisePermutationConfig.build_from_yaml(
    data / "SR1_prelim_cohen_pairwise_permutation_config.yaml")
pairwise = PairwisePermutationAnalysis(ratings, pairwise_config).run()

print(pairwise)
```

```
Pairwise Cohen's κ, 6 pairs: mean = 0.496 [0.387, 0.608] (95% CI, method: bca, n=4000), correlated bootstrap
  199 subjects; 4 raters; unweighted; each pair on the subjects both raters rated; seed 42
    raters              κ  95% CI          subjects
    rater0, rater1  0.539  [0.376, 0.681]       199
    rater0, rater2  0.453  [0.296, 0.613]       199
    rater0, rater3  0.425  [0.288, 0.565]       199
    rater1, rater2  0.553  [0.396, 0.701]       199
    rater1, rater3  0.522  [0.383, 0.654]       199
    rater2, rater3  0.481  [0.337, 0.619]       199
```

Each pair is a full `CohenKappaResult` in `pairwise.pair_results`, and
`pairwise.to_frame()` gives the table as a DataFrame.

And what a fifth reviewer would have done to the number:

```python
from interrater import ExtremalInjector, ExtremalInjectorConfig

injector_config = ExtremalInjectorConfig.build_from_yaml(
    data / "SR1_prelim_extremal_injector_config.yaml")
augmented = ExtremalInjector(ratings, injector_config).inject()

FleissKappaAnalyzer(augmented, config).estimate().point_estimate   # 0.563, up from 0.493
```

An added rater with no independent judgment, who only follows the majority
of the other four, raises this panel's reported reliability by 0.07. No
blind reviewer can do that, but raters who discussed cases or saw each
other's answers move in that direction. (The seed matters: with four
reviewers and three categories a majority can tie, and ties are broken at
random.) See
[What if one of your raters were someone else?](https://djarenas.github.io/packages/interrater/rater_substitution/)

Worked configurations for eleven datasets, six of them from real systematic
review screenings, are in [`example_data/`](https://github.com/djarenas/Inter-Rater/tree/master/example_data/),
each with the reference values it should reproduce; one folder holds every
table from the statistical background page as ratings.

## Background

`interrater` is the successor to
[Inter-Rater v1](https://github.com/djarenas/Inter-Rater/tree/v1.5), described in
[arXiv:1809.05731](https://arxiv.org/abs/1809.05731) (2018) and archived at
[Zenodo](https://doi.org/10.5281/zenodo.1227660). Version 1 has been used in
published systematic reviews and is cited in peer-reviewed research. Version 2
is a complete rewrite in object-oriented Python, undertaken to fix maintenance
issues and limitations that emerged from real-world use. Version 1 remains
available at git tag `v1.5`.

In this package a **panel** is a set of raters and the ratings they gave a set
of subjects. A pair or subset of raters, with their ratings, is a smaller panel
drawn from it.

Further reading:
- [Statistical background](https://djarenas.github.io/packages/interrater/statistical_background/): chance terms, rare conditions, more than two raters, incomplete data, with every number reproducible.
- [Why objects?](https://djarenas.github.io/packages/interrater/why_objects/): the design choices behind the objects.
- [Why pairwise?](https://djarenas.github.io/packages/interrater/why_pairwise/): why the package reports every pair of raters.
- [What if one of your raters were someone else?](https://djarenas.github.io/packages/interrater/rater_substitution/): rater injection.
- [Roadmap](https://djarenas.github.io/packages/interrater/roadmap/): what version 2 added and what is coming.

## How to cite

If you use this software, please cite both the software and the paper
describing the method it implements. Citation details are in
[`CITATION.cff`](https://github.com/djarenas/Inter-Rater/blob/master/CITATION.cff)
(on GitHub, the "Cite this repository" button in the sidebar formats it for
you).

Arenas, D. J. (2018). Inter-Rater: Software for analysis of inter-rater
reliability by permutating pairs of multiple users.
[arXiv:1809.05731](https://arxiv.org/abs/1809.05731).
All versions are archived at
[Zenodo](https://doi.org/10.5281/zenodo.3630831); the DOI resolves to the
latest release.

## License

GNU General Public License v3 or later. Same license as version 1.
