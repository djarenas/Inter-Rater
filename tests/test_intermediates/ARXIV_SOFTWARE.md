# interrater: agreement analysis with declared decisions, pairwise structure, and synthetic raters

**D. J. Arenas**
Philadelphia, PA, USA

**Target:** arXiv, stat.ME (primary), cross-list stat.AP. v1 was stat.OT.

---

## Abstract

> Where no ground truth exists, agreement coefficients are useful in providing
> context on how consistently raters give the same label to the same subjects.
> Different agreement coefficients, such as Cohen's and Fleiss' kappa, Gwet's
> AC1 and Krippendorff's alpha, correct for chance agreement in different
> ways. Whichever is chosen, the coefficient is the last step of a chain of
> decisions, such as what to do with mislabels (e.g. "0" typed for "o"), what
> to do with missing ratings and unbalanced designs, what to do when one
> category dominates, and how to build and interpret confidence intervals.
>
> interrater is a Python package for researchers who need the decisions behind
> the number recorded, as reproducible research increasingly asks. The rating
> task, the cleaning rules and the resampling are each
> declared in short configuration files, readable without programming, that
> can be archived with a manuscript and re-run. The data is checked against
> the declared task, the cleaner reports what it changed, and analyzers
> decline data their coefficient is not defined for. The design is object-
> oriented: analyzers share one interface, configurations are objects that
> check themselves, and results are immutable records of how they were made,
> so a new coefficient, rater type or plot is one more class.
>
> Raters may in reality not be interchangeable, and a single panel coefficient
> cannot show if one or more raters tended to disagree more than others. The
> package therefore computes a coefficient with an interval for every pair or
> subset of raters, an interval on their mean that accounts for shared
> subjects, and plots of that structure. It also adds synthetic raters of
> declared kinds to show how far a number depends on the panel. Screening data
> from systematic reviews, and other worked examples, ship with the package.
>
> It is available on PyPI under GPL-3.0-or-later.

---

## 1. Introduction

Many endeavors must employ decisions for which there is no ground truth. Experts
are asked to sort cases into categories where no laboratory test or gold
standard can settle the matter. For example, a psychiatrist choosing a primary diagnosis
among different options [@re13; @sf74]; a pathologist examining a slide for cancer; an abstract reviewer deciding whether the study will provide information to their review once the PDF is inspected. Those categorizations are not idle: interventions are chosen and phenomena are studied on the basis of them. Therefore, when data depends on multiple categorizations from different raters (people, algorithms, LLMs [@gil23; @zie24]), it is important to ask how well they agreed. 

The agreement statistics carry one very important consideration: chance correction. One example describes why. Suppose two professors grade the same class, and they tend to pass 90% (whether by their habits or by explicit percentage instructions), but the grading criteria
are different; one
grades on creativity and the other on grammar and structure. Although they are grading on completely different criteria, they will on average agree on 82% of students by chance alone (0.9 × 0.9 + 0.1 × 0.1) [@ar18]. Percent agreement is therefore not enough. Chance-corrected coefficients, such as Cohen's kappa [@ch60], Fleiss' kappa [@fl71], Gwet's AC1 [@gw08] and Krippendorff's alpha [@hk07], take into account the agreement expected by chance, and they differ mainly in how they model chance.

In practice, agreement is usually reported as a single chance-corrected coefficient: a kappa, an alpha, an AC1; and that number then carries a great deal of weight. It appears
in the methods section. It is compared against a threshold [@re13; @kra12]. It is used to decide whether a screening process was sound, whether an annotation scheme is usable,
whether a panel of readers can be trusted. However, that number is the last step of a chain of decisions made before it: how to read labels that do not match the categories, such as "0" typed for "o"; what to do with subjects some raters skipped, or with a design in which
subjects were rated different numbers of times; what to do when one category dominates; and how to build the confidence interval. Each of these can
change the number,[@mw87] and few of them reach the paper. A single coefficient also
hides what produced it: the same kappa can come from quite different
combinations of observed agreement, bias between raters and prevalence
[@bbc93], and an overall kappa can hide that one category accounts for most of
the disagreement [@mw87]. Many are made implicitly, so that the route taken seems predetermined to the analyst [@gl14]. 

Reporting guidelines ask that the analysis be described, with the reasons for each choice and the software used [@kot11], and the reproducible-research standard asks for the data and code to be made available [@pe11]. Incomplete reporting and irreproducibility has been documented in
other fields [@st18; @tr22] and in agreement analyses specifically [@lsb02; @han24]. Choices in data cleaning, wrangling, and other choices are also known to potentially impact studies and reproducibility [@sil18].  This has motivated "multiverse analysis": running the same analysis across every reasonable combination of data-processing choices, to show how far the result depends on them [@stg16].

`interrater` is built around declaring those decisions in short files that are
archived with the manuscript and re-run, the executable specification that
guidelines for reproducible computation recommend over notes [@snt13]. An analysis is
described in short YAML files: the semantics of the rating task (how many
raters, which categories, and whether they are ordered); the cleaning rules
(which markers mean "not rated", which mislabels to repair, what to do with
unknown labels and unused categories, and how much data a rater or subject
needs to be kept); and the resampling and interval method. The cleaner
checks every cell against the declared task and returns a report of what it
matched, dropped and changed, which can itself be saved as YAML, and the
analyzers decline data their coefficient is not defined for. Eight coefficients
are available: Scott's pi, Cohen's, Fleiss', Conger's and Light's kappa,
Brennan–Prediger, Gwet's AC1 and Krippendorff's alpha. The package is on PyPI
under GPL-3.0-or-later.

A panel coefficient summarizes all raters in one number, and some, such as Fleiss'
kappa and Krippendorff's alpha, assume the raters are interchangeable
[@kpn02; @hg22]. In practice they often are not. Version 1 introduced
pairwise diagnostics and plots for the fact that some pairs of raters
may agree more than others [@ar18]. Version 2 computes any of its
coefficients for every pair of raters, or every subset of a given size, each with a
bootstrap interval. It also reports their mean, with an interval that resamples
subjects once per draw so that the dependence between pairs rated on the same
subjects is kept. 

The design is object-oriented. Every analyzer shares one interface and accepts
any validated `Ratings` object; every configuration is an object that checks
itself when it is created, so that, for example, a BCa interval requested for a
resampling scheme that cannot support one is refused before any data is
touched; and every result is an immutable record of the decisions that
produced it, such as the interval method requested and the one used. A new coefficient, plot or kind of rater is
therefore one more class rather than a change to the existing ones. Synthetic
raters are the clearest case. Because a `Ratings` object cannot be modified,
the package returns a new one with a hypothetical rater of a declared kind
appended, such as a reviewer who always sides with the majority, one who
guesses at the panel's base rates, or one who picks a category none of the
others chose, named so that it cannot be mistaken for a real one. These show
how far a coefficient depends on the panel: on one screening panel shipped with
the package [@SR3_JGIM2019], adding a reviewer who sides with the majority raises Fleiss' kappa
from 0.675 to 0.755, and adding one who picks a category no one else chose
lowers it to −0.226. An injected panel is a sensitivity analysis, not data,
and the original ratings are kept.

`interrater` is meant for analyses whose number has to be defended or re-run:
where a reviewer or collaborator may ask what was done with the subjects only
one person rated, whether one reader was pulling the result, or how the
interval was built. It asks for more at the outset than a one-line function
call, and in return the decisions are written down, any one of them can be
changed and the analysis re-run, and the configuration files can be archived
with the manuscript. Version 1 computed a coefficient for every pair of raters,
proposed plotting the pairwise agreements, and in its closing section suggested
comparing the panel coefficient with the average of the pairwise ones and
extending the method to subsets of raters [@ar18]; version 2 is a rewrite that
implements both. Version 1 was used in five systematic review projects,
reported in six peer-reviewed papers and one preprint [@SR1_OSF2018;
@SR2_JSRC2019; @SR3_JGIM2019; @SR4a_PLoS2020; @SR4b_EDM2022; @SR4c_JABFM2022;
@SR5_CocCardio]; the screening rounds from all five ship with the package and
are the data behind the screening examples here.

Section 2 sets out the notation and the coefficients' chance models. Section 3
describes the declared pipeline and the validated data objects. Section 4 shows
how interchangeable the panel's raters are, through the pairwise and subset
analyses and the interval on their mean. Section 5
validates the implementation against published values and five independent
packages. Section 6 compares the design with 22 existing packages. Section 7
states the limitations and future work. Section 8 gives availability and
concludes.

---


## 2. Background and notation

### 2.1 Notation

Notation follows version 1 [@ar18, Appendix A] so that the two papers can be read
together. `N` subjects are each rated by `n` raters into one of `k` mutually
exclusive categories. The counts matrix `n_ij` has one row per subject and one
column per category, so `n_ij` is the number of raters who assigned subject `i`
to category `j`, and each row sums to the number of ratings that subject
received.

Agreement within a subject is the proportion of rater pairs on that subject that
match,

    P_i = [ 1 / (n(n-1)) ] * SUM_j n_ij (n_ij - 1),

and observed agreement is its average over subjects, `P_o = (1/N) SUM_i P_i`.
The marginal rate for category `j` is obtained by averaging each subject's share
`p_ij = n_ij / n` across subjects, giving `p_j = (1/N) SUM_i p_ij`. Expected
agreement under the pooled chance model is `P_e = SUM_j p_j^2`, and

    kappa = (P_o - P_e) / (1 - P_e).

Three extensions are needed here that version 1 did not require. Where raters
disagree by a graded amount rather than simply matching or not, a weight matrix
`w` with `w_jj = 1` replaces the indicator of a match in both `P_o` and `P_e`
[@ch68]. Where a coefficient is computed for a pair of raters rather than a panel,
the pair is written `(a, b)` and the coefficient `kappa_ab`. And where a subject
was not rated by every rater, `n_i` denotes the number of ratings subject `i`
actually received, replacing `n` in `P_i`; subjects with fewer than two ratings
contribute no pairs and therefore contribute nothing.

### 2.2 The coefficients differ in one place

Every coefficient used here except Krippendorff's alpha has the form
`(P_o - P_e) / (1 - P_e)`. They agree on `P_o`. **What separates them is `P_e`:
each embodies a different answer to the question of what agreement would have
occurred without any shared understanding of the task.** That is a modelling
assumption, not a computational detail, as Maxwell observed of chance-corrected
coefficients in general [@mx77], and it is the reason the same data
yields different numbers.

| coefficient | chance model | raters |
|---|---|---|
| Scott's pi [@sc55] | pooled marginals, `SUM_j p_j^2` | 2 |
| Fleiss' kappa [@fl71] | pooled marginals | 2+ |
| Cohen's kappa [@ch60] | each rater's own marginals, `SUM_j p_j,a p_j,b` | 2 |
| Conger's kappa [@cg80] | each rater's own marginals, averaged across pairs | 2+ |
| mean of pairwise Cohen's ("Light's kappa") [@li71; @cg80] | as Cohen's, averaged over pairs (see Appendix A) | 2+ |
| Brennan–Prediger [@bp81] | uniform, `1/k` | 2+ |
| Gwet's AC1 [@gw08] | agreement arising when a rater is guessing | 2+ |
| Gwet's AC2 [@gw15; @gw21hb] | as AC1, with agreement weights: `T_w/(k(k-1)) SUM_j p_j (1 - p_j)`, `T_w` the sum of the weights | 2+ |
| Krippendorff's alpha [@hk07] | pairs of values drawn from all pairable ratings, pooled | 2+ |

Conger [@cg80] raised two objections to the pooled chance term that are worth
stating because they are checkable: when the raters' marginal distributions
differ, Fleiss' kappa is negative for chance-generated data, and it does not
reduce to Cohen's kappa for two raters. Neither is a reason to avoid it, but both
show that the pooled and individual-marginal families are not variants of a
single coefficient.

Version 2.1 computes all of these except AC2, which version 2.2 adds as the
weighted form of AC1. The ordinal, interval and ratio forms of Krippendorff's alpha are
planned for later 2.x releases.

Krippendorff's alpha is built on disagreement rather than agreement,
`alpha = 1 - D_o / D_e`, pooling pairable ratings rather than averaging over
subjects.

Gwet's chance term is worth stating explicitly because it is the clearest
illustration that the chance model is a choice. Rather than asking what two
independent raters would produce, it asks how much agreement arises from
occasions when a rater is guessing [@gw08] — so chance agreement requires somebody
to be guessing, which is a different account of the world from `SUM_j p_j^2`.

Which chance model is appropriate has been debated since kappa was introduced
[@ch60; @zw88; @ap08]. This package takes no position: it implements both
families and leaves the choice to the analyst.

### 2.3 Variances

Published variance formulas exist for several of these coefficients. This
package implements the Fleiss variance and will construct an interval from it on
request, under a name stating that the width assumes the coefficient is zero; it
is not the default, and every interval reported here comes from resampling.
Section 5 gives the reason and Appendix B sets out what the literature
recommends and where it disagrees with itself.

## 3. Archivability, Readability, and Reproducibility: Configuration objects

### The pipeline challenges

An agreement analysis is a pipeline rather than a formula. Ratings are read
from a file in some layout; labels are matched to categories; absence markers
are interpreted. The data is then examined: whether it is complete, or at least
balanced, what its pattern of missing ratings looks like, whether one
category dominates, and whether the raters used the categories at similar rates.
What that shows leads to further decisions: which subjects
or raters to drop for having too little data, which coefficient to compute, how
to build the interval (details on this choice in Section 4 and Appendix B). Each stage carries a decision, and each decision can change the calculated coefficient at the end, and how it is interpreted.

Our intent is not to criticize; as Gelman and Loken put it, "Criticism is Easy,
Research is Hard" [@gl14], and the pipeline is only one of the moving parts of a
research design and its implementation. Instead this package design tries to help one part of the analysis problems by fixing one of the 
problems with the ubiquitous scripts. A script tends to be long, it is environment-
dependent, and it interleaves the decisions that matter with the plumbing that
does not. Scripts are flexible, but those deposited with published papers often fail to
re-run and run to hundreds of lines [@tr22]. The trade-off is further that the question a methodologist wants answered (i.e. what happened to the abstracts where one reviewer abstained) is a few lines somewhere inside several hundred, and finding them requires reading all of them. Worse, the reviewer
competent to judge the methodology may not be the one able to read the
code. One can even argue that even a reviewer who can read it should not have to work through
several hundred lines to find out what was decided. The time, energy, and the chance
for missing errors is too costly in such a script fashion. Lastly, scripts change. An analyst serving several requesters
edits the same scripts as new requests and new information arrive, and keeping
the version that produced each reported result is easy to neglect: the script
archived with a paper may not be the one that produced its numbers. Guidelines
for reproducible computation ask that every result be traceable to how it was
produced and that scripts be kept under version control [@snt13], and research
code "quickly becomes unusable or unintelligible after meeting its initial
purpose" [@tr22]. As reviewed below, configuration files help with many of these problems: what
was decided is short, readable, and kept apart from the code that carries it out.

### Towards a pipeline completely defined by configuration objects

A configuration file is short, declarative, and legible to someone who does not
program. It can be easily compared between a pilot round, a main round, and
later amendments.

In `interrater`, meanings and decisions are abstracted into objects that can be
read from YAML files. The semantics of the rating task (who rated, what the
intended categories are and their kind), the cleaning rules (which strings mark
a missing rating, which mislabels to repair, and what to do with a value that is
neither) and the resampling procedure are each declared in a file that can be
kept under version control; for pairwise and subset analyses, so is the
coefficient. The analysis is reproduced by
re-running those files with a package validated against published results
(Section 5), not by re-reading and re-running a long script. Every
configuration class refuses keys it does not recognise and names the nearest
valid one, so a typo in a YAML file is an error rather than a setting silently
ignored, and options that are not consistent with each other are refused in the
same way.

Declaring absence matters. One of the screening rounds distributed with this
package marks an unrated cell with the letter `o`, in a task whose categories
include `0`: an unfortunate choice of labels made in the original review. In version 1 the categories were
set in a script, and a user re-running one of these analyses understandably read
`o` as a mistyped `0` and converted it, turning 3,231 unrated cells into ratings
and producing a negative kappa [@ir_issue2]. A configuration file declaring
`categories: ['1', '0', '-1']` and `missing_values: ['o']` would have said which
was which. In version 2, if that marker is not declared, the
cleaner stops before any coefficient is computed: it names the rater, counts the
responses that are neither a category nor a marker of absence, shows them
(`o`), and lists three remedies: repair them, declare them as missing, or treat
unknown values as no rating.

### Validated data objects improve code extendability

Building a `Ratings` object, by the cleaner described above, gives the rest of the
package a contract in the sense of design by contract [@me92]. A `Ratings` object
holds a matrix of ratings along with their meanings, in the form of a semantics
object, and its constructor refuses anything that breaks the contract rather than
repairing it. Once one exists, nothing downstream needs to check that its values
are in range, that its shape matches the declared raters, that every declared
rater rated something, or that every subject was rated at least twice.

Contrast this with a script that works on a bare array and functions. NumPy arrays
are useful because they are flexible, but by themselves they carry no record of
how many categories were available, which rater produced which column, or whether
a blank cell means "not rated" or "lost in transfer". A function handed one cannot
refuse data its coefficient does not apply to, because it cannot tell, unless the
analyst remembers to call a validating function before every coefficient, which
becomes harder as an analysis grows.

Every analyzer takes a validated `Ratings` object rather than a bare array, so by
the time a coefficient is computed these questions have already been answered, and
the answers travel with the data instead of being re-derived, differently, by each
coefficient in turn. The same holds for anything built on top: a new plot or
analyzer states the type of object it accepts and needs no checks of its own.

Declared categories also make an unused category visible. Brennan–Prediger and
Gwet's AC1 count the categories in their chance term, so a category nobody chose
changes them, while Scott's pi and Fleiss' and Cohen's kappa do not move. The
cleaning report says which declared categories went unused.

### Standardized reports and result objects

Each step of the pipeline returns a standardized report object. For example, cleaning 
incomplete data may result in having to drop subjects and raters if they do not have 
enough data. Instead of having to write script lines to check the result, interrater has
reports that are meant to show the important pipeline results. `Synthetic_with_drops`, a made-up screening of 30 abstracts by
8 reviewers shipped with the package, asks for at least two ratings per reviewer
and per abstract. Listing 1 is its cleaning report.

**Listing 1.** Cleaning report for `Synthetic_with_drops`, as printed by
`print(cleaner.report)`, with one long line wrapped.

\begingroup\scriptsize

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
    raters     : eve (1 rating), fay (1 rating), gil (1 rating)
                 fell below min_ratings_per_rater and were dropped

    Your Ratings carries the effective declaration, not the one you wrote.
    The effective declaration is in summary() in the shape a semantics
    YAML takes, if you want to adopt it.
```

\endgroup

The drops cascade: removing a reviewer can leave an abstract with one rating, so
the rule is applied again until a pass removes nothing, here after four passes.
Each removed reviewer is named with the count they were judged on, and the report
says that the `Ratings` object now describes five reviewers, not the eight
declared. The report can be saved as YAML together with the cleaner configuration
and the package version, so it is archived with the rest.

A coefficient is returned in the same way, as a result object rather than a
number. Alongside the point estimate and its interval, it holds the observed and
chance terms the estimate was built from, the agreement profile of the data, the
balance and rater profiles, and the weighting. It checks itself when it is built:
the terms must rebuild the estimate, and a quantity that does not apply to the
coefficient holds the reason it does not, never an empty value. Printed, it gives
the essentials in three lines (Listing 2), including whether Fleiss' exact formula
applied.

**Listing 2.** A Fleiss' kappa result for SR3 [@SR3_JGIM2019], as printed by
`print(result)`.

\begingroup\footnotesize

```
Fleiss' κ = 0.675 [0.602, 0.739] (95% CI, method: percentile, n=1000)
  Po = 0.943, Pe = 0.824; κ_max not computed (pooled shares)
  770 subjects; 3 raters; unweighted; exact formula; seed 42
```

\endgroup

The printed form is written once, in the class every coefficient's result inherits
from: name, estimate and interval on the first line, what the estimate is made of
on the second, and the data on the third. A new coefficient's result declares its
name and fills in its own second and third lines; the rest is inherited.

Together, the configuration files, the reports and the
result objects are the archivable artifact.

### Towards never-silent and easy-to-find errors

An error in `interrater` is raised when an object is built, not later inside a
loop, and it says what was wrong, where, and what to do instead. Two moments
matter. (The messages below are as the package prints them, wrapped to fit the
page.)

The first is configuration. Had the analyst in the `o` example above declared `0`
as the missing-value marker, the cleaner would refuse before reading a single
rating, because `0` is also a category:

\begingroup\scriptsize

```
[RatingsCleaner] Error: the config treats ['0'] as meaning no rating, but ['0']
is a declared category. A response a rater was offered cannot also be a marker
for absence.
```

\endgroup

The second is analysis. Fleiss' exact formula requires every subject to have the
same number of raters. By default the analyzer refuses data that does not, and
says how the data falls short and what the two remedies are. On a small made-up
panel:

\begingroup\scriptsize

```
[FleissKappaAnalyzer] Error: [GroupAnalyzer] Error: config.balanced_data_only=True
but data is unbalanced. Subjects have varying numbers of raters: {2: 1, 3: 3}.
Either set balanced_data_only=False to accept unbalanced data, or provide
balanced data (constant raters per subject).
```

\endgroup

Inheritance keeps these checks in one place. The rule that a seed must be an
integer is written once, in the configuration every analyzer's configuration
inherits from, and the error names each level it passed through:

\begingroup\scriptsize

```
[FleissKappaConfig] Error: [GroupCoefficientConfig] Error: [AnalyzerConfig] Error:
random_state must be an int (default 42) so the run can be reproduced, got NoneType
```

\endgroup

From the message alone, a reader can tell that the request was for Fleiss' kappa
and that the rule it broke belongs to every analyzer. These errors were one of the
motivations for the object-oriented design: because each check lives in one class
and runs when an object is built, it fails at its cause and can say exactly what
to change.


### Visualizing the structure of validated objects

Some properties of the data are easier to see than to read, and are worth
seeing before any coefficient is computed. `interrater` draws them from the
validated objects themselves: which raters shared which subjects, how many
subjects each rater rated, and how many raters each subject received. Because
they take the validated objects, the plotting code, like any new code built on
the package, needs no checks of its own on the data: the design described above
at work.

On partially crossed data, the first of these is the context any pairwise table
needs. In the main screening round of SR1 [@SR1_OSF2018], where each abstract
was read by two of four reviewers, the six pairs rest on between 164 and 426
shared abstracts (Figure 1), a difference that a table of pairwise coefficients
does not show.

![Subjects shared by each pair of reviewers in the main screening round of SR1
(1,617 abstracts, four reviewers, each abstract read by two). The diagonal is
each reviewer's own total. Drawn by `RaterProfilePlotter.draw_overlap()` from
the validated `Ratings` object.](figures/fig1_sr1_overlap.pdf){width=60%}

The plots also show what failed. In the pairwise and subset plots, a pair or subset whose bootstrap
produced no interval, because every draw failed, is drawn hollow, with a legend
entry saying so, rather than as a point that was simply never bootstrapped.
And because every analysis returns a result object of a known type rather than a
bare number, a new analysis becomes plottable by returning that type, not by
growing another bespoke script.

The same holds for results. Continuing Listing 2, two more lines draw the
bootstrap distribution behind the interval and the agreement within each category:

```python
result = FleissKappaAnalyzer(ratings, config).estimate()
print(result)                                    # Listing 2
plot_bootstrap_distribution(result)
plotter = AgreementProfilePlotter.build_from_result(result)
plotter.draw_specific_agreement()
```

Neither plotter re-checks the data. Each checks only that it was handed the kind
of result it draws, for example that the interval is a bootstrap one whose draws
were kept; the counts, raters and categories were settled when the result was
built.


## 4. Visualizing how interchangeable the panel raters are

### The information lost in one coefficient

A panel coefficient is one number for many raters and categories, and it hides
at least three things (Section 1). It cannot say which rater differs from the
others; it averages over categories, so that one category can account for most
of the disagreement [@mw87]; and the same value can come from different mixes of
observed agreement, bias between raters and prevalence [@bbc93]. Cohen's and
Conger's kappa use each rater's own category rates, but they too return one
number.

Raters differ in practice. Abstract reviewers, for example, differ in their
experience of the topic, their familiarity with the process, and the time they
spend on each item, and raters can differ even in how often they use each
category [@ch60; @zw88]. Even where raters are believed interchangeable, such a
difference "alerts us to something that may be important and should be
investigated further" [@bbc93].

SR4 [@SR4a_PLoS2020; @SR4b_EDM2022; @SR4c_JABFM2022] shows both. Its four
reviewers screened the same 787 abstracts. Three marked between 18% and 21% of
them for inclusion, and the fourth 13.6% (Figure 2a). The reviewers agreed on 95%
of the rater pairs involving an exclusion but on only 76% of those involving an
inclusion (Figure 2b), so almost all the disagreement lies in the rarer category.
Both come from the agreement profile that every result carries.

![SR4 agreement profile (787 abstracts, four reviewers). (a) The share of each
reviewer's ratings in each category. (b) For each category, its prevalence and
the share of rater pairs involving it that agree on it. Drawn by
`AgreementProfilePlotter` from the validated `Ratings` object.](figures/fig2_sr4_profile.pdf){width=100%}

The pairs show where the disagreement sits. In SR4, the three lowest of the six
pairwise coefficients all involve the reviewer who included least, and they do
under each of the four chance models in Figure 3: Cohen's kappa and Scott's pi,
which take chance from the raters' category rates, and Gwet's AC1 and
Brennan–Prediger, which do not. What changes is how far that reviewer stands
apart. Under Cohen's kappa their three pairs range from 0.583 to 0.687 and every
other pair is at least 0.752; under AC1 all six pairs lie between 0.839 and
0.923. Cohen's kappa and Scott's pi nearly coincide pair by pair, even for that
reviewer: with two categories, the gap between their chance terms is half the
square of the difference between the two raters' inclusion rates, here at most
0.003. On SR3 [@SR3_JGIM2019], by contrast, the three reviewers' pairs span only
0.649 to 0.697.

We show four coefficients to illustrate that changing the coefficient is a
one-line change to the configuration, not to suggest computing several and
reporting the most favourable, which is one of the forking paths Gelman and Loken
describe [@gl14]. Which coefficient fits a study is a decision for its protocol,
made before the data are seen and recorded with the rest of the configuration. In
screening, most abstracts are expected to be irrelevant, which is the kind of
situation Gwet proposed AC1 for [@gw08]. Had we declared a coefficient in the
protocols of the original reviews, that would have been a reason to consider AC1;
Section 2 leaves the choice to the analyst.

A reviewer who stands out is not necessarily the one who is wrong: they may know
more about the topic than the others, or less. The pairs show where to look, not
who is right.

![Pairwise agreement in SR4 (787 abstracts, four reviewers) under four
coefficients: (a) Cohen's kappa, (b) Scott's pi, (c) Gwet's AC1, (d)
Brennan–Prediger. Each pair appears under both of its reviewers, with a 95%
percentile bootstrap interval. The dashed line and band are the mean of the six
pairs and its interval, resampling subjects once per draw (4,000 resamples, seed
42). Drawn by `plot_pairwise_permutation`.](figures/fig3_sr4_pairwise.pdf){width=100%}

Subsets show the same structure as the panel grows. Figure 4a is a simulated
panel of eight equally skilled readers, shipped with the package: every subset of
every size gives about the same Fleiss' kappa, 0.392, which is what an
interchangeable panel looks like. In Figure 4b, three raters who guess at the
panel's base rates have been added with the package's `PooledInjector`, and the
analysis takes the augmented `Ratings` object like any other. The subsets now
split into bands, one for each number of guessers they contain: at size two,
pairs of readers sit near 0.4 and any pair with a guesser near 0. The mean over
all subsets of a given size is 0.193 at every size, because averaging over all of
them counts every pair alike; the structure is in the spread, not in the mean. On
SR4, the same analysis with subsets of three gives its highest value to the one
subset without the reviewer who included least.

![Fleiss' kappa over subsets of readers. (a) Eight simulated readers, each with
90% sensitivity and specificity, on 1,000 biopsies with 10% prevalence. (b) The
same readers and three raters injected by `PooledInjector`, who answer at the
panel's overall category rates. Each dot is one subset; diamonds and whiskers are
the mean over subsets of that size and its 95% percentile interval, resampling
subjects once per draw (500 resamples, seed 42). Drawn by
`plot_subset_strip`.](figures/fig4_biopsy_strip.pdf){width=100%}

### Clearly defined Intervals that estimate what they claim

Interval estimation for these coefficients is not trivial as it involves some choices in the details
and interpretation can be dependent on ...

One choice is parametric, The variance Fleiss published is derived under the hypothesis that the
coefficient is zero (Section 2.3). That this is the wrong hypothesis to build
an interval on is not our observation: Zapf and colleagues established it by
simulation across 81 scenarios, found the asymptotic interval for Fleiss' K
undercovering at sample sizes up to a thousand, and concluded that it "should
not be used" [@za16]. Their recommendation was the bootstrap, and this package
follows it. Version 1 used this variance [@ar18]; version 2 replaces it with the
bootstrap.

Reporting the mean of the pairwise coefficients — Light's kappa [@li71; @cg80] — requires an
interval, and that interval must respect the fact that every pair is computed
on the same subjects. Resampling subjects once per draw and recomputing all
pairs on the resampled data preserves that dependence; treating the pairs as
independent does not. On the five shipped rounds in which every reviewer rated
every subject (all but one subject, in one round), the independent procedure
understates the width of the interval on the mean by 25% to 46%, and the error
grows with the number of pairs: 25% and 27% with three pairs, 41% to 46% with
six. On a round in which almost every subject was rated by exactly two of four
reviewers, so that the pairs share almost no subjects, the two widths differ by
1.3%, as they should. (Percentile intervals, 4,000 resamples, seed 42.)



*[Moved from §3, 2026-12-01: draft on the bootstrap CI result object.]*
For example, instead of just giving a lower and higher bound for a confidence interval, the
BootstrapCIResults holds: (1) the method
that was requested, (2) the method actually used (they differ when BCa cannot apply
its correction and falls back), the number of resamples, how many of them
failed, and whether its bounds rest on fewer usable resamples than its method
is normally given. (Doesnet it also hold the bootstrap distributions)

*[PLACEHOLDER (2026-11-30): intervals before p-values. Maclure and Willett:
the purpose is "to estimate the degree of agreement, not to test a null
hypothesis of no agreement. Significance can always be achieved by increasing
sample size" [@mw87]. Say why the package reports an interval with every
estimate and what its hypothesis test is for (2.2: one-sided by default).]*

Section 6 compares this with what existing packages report for the
mean of pairwise coefficients.


## 5. Validation

*Not drafted. Working notes for §5 are in `ARXIV_SOFTWARE_NOTES.md`.*


## 6. Comparison with existing packages

*Not drafted. Planned 2026-11-26: method sentence (how the 22 were chosen), one
table of packages × features, and a short paragraph on overlaps and
differences (magree, grassr, raterkit, misskappa). The survey paragraph now in
§3 and the comparison claims in §4 move here. Drafted after §4. Working notes
in `ARXIV_SOFTWARE_NOTES.md` ("Survey set fixed 2026-11-26").*

**[MOVED HERE 2026-11-26 — raw material, to be redrafted into §6.]**

*From §3 (survey paragraph, agreed 2026-11-26; current against the 22)*

Many existing packages compute agreement coefficients in a line or two;
interrater adds configuration files for the pipeline that leads to them. We
examined 22 R and Python packages: widely used ones, and recent ones whose
features are closest to interrater's [@irr; @statsmodels; @irrCAC; @psych; @DescTools; @rel; @raters; @irrNA; @vcd; @epiR; @agRee; @nltk; @krippendorff; @scikit-learn; @pingouin; @llm-classification-validator; @interrater-lm; @krippendorffsalpha; @magree; @raterkit; @grassr; @misskappa]. In twenty of them every decision
is a function argument, made in the script that calls the package and not
recorded once the session ends [@irr; @statsmodels; @irrCAC; @psych; @DescTools; @rel; @raters; @irrNA; @vcd; @epiR; @agRee; @nltk; @krippendorff; @scikit-learn; @pingouin; @interrater-lm; @krippendorffsalpha; @magree; @grassr; @misskappa]. Two read a configuration file. One
declares how the analysis is run (resample count, confidence level, seed,
decision thresholds), while its categories are inferred from the labels that
appear in the data [@llm-classification-validator]; the other declares the
category set and measurement level and refuses labels outside it [@raterkit].
Several others accept the category set as an argument [@irrCAC; @krippendorff;
@statsmodels; @misskappa]. None that we examined declares how an absence is
marked or what to do with a label outside the set. None returns a record of
which cells its input handling changed: most omit incomplete subjects and
report at most how many remained or were dropped [@irr; @grassr], and one
records when it switched to a fallback estimator [@misskappa]. Eight offer a
bootstrap interval [@rel; @raters; @agRee; @interrater-lm; @llm-classification-validator; @raterkit; @grassr; @krippendorffsalpha]; two withhold the interval when too many resamples
fail [@raterkit; @grassr], and one of them then states how many succeeded
[@grassr], but none reports the number of failed resamples alongside an
interval it does give.

*From §4 (plots). ⚠ Out of date: magree plots each rater's kappa with its interval (H174); grassr plots a pairwise PABAK heatmap for divergent binary panels (H170); raterkit draws a rater-vs-rest forest for its demo only (H164). Rewrite before use.*

Across the
seventeen packages surveyed we found no plotting function for agreement structure
at all. The two plotting functions that exist in this space are a two-rater
Bangdiwala agreement chart [@vcd] and a Bland–Altman plot for continuous measurements
[@agRee]; neither shows the pairwise structure of a panel. The same holds for the
other things worth looking at rather than reading: how evenly the rating load
fell across raters, how the coefficient moves as subsets of raters are taken,
what happens to it when the panel is perturbed. Each is a picture, none of them
has a plotting function in the packages we surveyed, and each is awkward to
assemble by hand because it requires re-running an analysis many times and
keeping the results aligned.

*From §4 (intervals on the mean of pairwise coefficients). Check irr and llm-classification-validator claims against H030/H080 before use; magree gives analytic variances for its own average (Fleiss/Conger form, not the mean of pairwise Cohen).*

The alternative is not merely to do this differently but, at present, mostly not
to do it at all. `irr::kappam.light` [@irr], the standard implementation of Light's
kappa, returns a z-test and no interval; its variance is a function of the
number of subjects and a chance-agreement term only, never touching the pairwise
kappas it has just computed, and it is derived under the hypothesis that the
coefficient is zero. That this is the wrong hypothesis to build an interval on
is not our observation: Zapf and colleagues established it by simulation across
81 scenarios, found the asymptotic interval for Fleiss' K undercovering at
sample sizes up to a thousand, and concluded that it "should not be used" [@za16].
Their recommendation was the bootstrap, and this package follows it. The one
implementation we found that does report an
interval for this quantity [@llm-classification-validator] constructs it by resampling the pair
estimates themselves, which measures dispersion among pairs rather than
sampling uncertainty: on our data it is 68% too narrow on one round and 58% too
wide on another, and it assigns a wider interval to the round with four times as
many subjects.

**[END MOVED MATERIAL]**


## 7. Limitations and future work

*Not drafted. Working notes for this section (written as "§6" before
2026-11-26) are in `ARXIV_SOFTWARE_NOTES.md`.*

*[PLACEHOLDER (author, 2026-11-30; moved from §3, 2026-12-01): future work. The
object-oriented, extendable design is meant eventually to support dashboards
showing the agreement profile, the raters and the rest together; first the object
design must be vetted and optimized. One or two sentences.]*


## 8. Availability and conclusion

*Not drafted. Working notes for this section (written as "§7" before
2026-11-26) are in `ARXIV_SOFTWARE_NOTES.md`.*

### 8.2 Conclusion

*Not drafted. Working notes for this section (written as "§7.2" before
2026-11-26) are in `ARXIV_SOFTWARE_NOTES.md`.*

*[PLACEHOLDER (2026-11-30): possible closing line, Maclure and Willett: "A
summary statistic is meant to be a tool for communication. If it does not
communicate well … or, worse still, if it misleads the reader by appearing to
say something it does not, then it is not a good tool" [@mw87].]*


## Appendix A. What the coefficients are called

The agreement literature reuses names across statistics that are not the same,
and one instance matters here because the package implements both. Light [@li71]
introduced a multiple-rater index in disagreement form; Conger [@cg80] generalised
it beyond the three-rater case Light had written out and showed that it reduces
exactly to the **mean of the pairwise Cohen's kappas**, an *average of ratios*.
The same paper offers a second statistic, a reformulation of Fleiss' kappa in
which `P_o` and `P_e` are averaged across pairs before the quotient is formed —
a *ratio of averages* — and it is this one that software calls "Conger's kappa."
The two differ by the covariance between the pairwise kappas and their pairwise
chance agreements, and coincide when that covariance is zero [@cg80]. To avoid
conflation,  we use the descriptive phrase "the mean of pairwise
coefficients" where precision matters. Other naming
collisions a reader of this paper may encounter are listed below. A review of the kappas and
the nomenclature is outside the scope of this writeup.

*[PLACEHOLDER: other naming collisions. Working notes for Appendix A are in `ARXIV_SOFTWARE_NOTES.md`. Added 2026-11-30: for two categories, one statistic, 2p_o − 1, goes by Bennett's S, Brennan–Prediger, Maxwell's RE coefficient [@mx77] and PABAK [@bbc93]; Byrt et al.'s bias-adjusted kappa is Scott's pi [@bbc93]; "Gwet's gamma" in one Python package [@agreement] is AC1.]*


## Appendix B. Interval estimation for agreement coefficients

*Not drafted. Working notes for Appendix B are in `ARXIV_SOFTWARE_NOTES.md`.*


<!-- References: generated from references.bib at build time, numbered by first appearance (see build.sh). The hand-numbered list this replaced is in references_handlist_before_keys.md. -->

::: {#refs}
:::
