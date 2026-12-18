# AI usage disclosure

Generative AI was used in developing versions 2.0.0, 2.1.0, 2.2.0 and
2.3.0 of `interrater`. The tool was Claude (Anthropic), used as a coding
and editing assistant. Several models were used at different points,
including Claude Fable 5.2 and Claude Opus 5.5. It was used for source
code, tests and documentation.

## What is the author's

The author made the architectural, design and statistical decisions. The
object-oriented design, the inheritance hierarchies, and the use of
configuration files are the author's ideas.

The decisions include the design of the package (declared semantics,
validated objects, results that record how they were made), which
coefficients and methods to implement, the pairwise and subset permutation
analyses, and how each coefficient behaves on unbalanced or missing data.
The pairwise approach dates to the original release, whose title names it:
"Inter-Rater: Software for analysis of inter-rater reliability by
permutating pairs of multiple users" (2018,
https://doi.org/10.48550/arXiv.1809.05731). Version 1.4 followed in 2020
(https://doi.org/10.5281/zenodo.3630832).

## How the AI assisted

- **Code.** The author wrote some classes, which the AI then edited or
  refactored. For the others, the author specified the design (attributes,
  methods, helper methods and constructors) and the AI implemented it to
  that specification. The AI also ran consistency checks across the package
  before release.
- **Tests.** This is where the AI was used most heavily. The AI wrote most of
  the test code at the author's direction. The reference values the tests
  check against come from published sources and other packages.
- **Documentation.** In some cases the author wrote a draft and the AI
  edited it. In others the author gave the content as bullet points and the
  AI wrote it up. In others the AI wrote a first draft at the author's
  direction and the author revised it. On the guide pages the AI also
  helped locate and format references, check quotations against the source
  papers, and check arithmetic. The AI was also very helpful in checking
  grammar, spelling, and readability.
- **Working documents.** The AI helped maintain the project's intermediate
  documents: to-do lists, plans listing which classes and files a fix
  touched (especially when one design change, error or improvement reached
  across many files), and a literature review built up one reference at a
  time as the author obtained the papers. Each literature entry records
  what the paper says, with quotations checked against the source.
- **Consistency and release work.** The AI drafted CHANGELOG entries and
  checked docstrings and READMEs against the changelog and the code,
  running the documented examples to confirm every quoted number and
  flagging stale text and dead code for the author to decide on. It checked
  citations against the source papers and, after each push, confirmed the
  repository matched the reviewed files.
- **Independent review.** A separate Claude session, reviewing the
  package as an outsider would, found a wrong result, a crash, and four
  documentation claims with counter-examples in 2.2.0. All were fixed in
  2.3.0. This was some of the most useful help the AI gave.

## Human oversight

The rule was that every change was proposed first and made only after the
author approved it. The work was iterative: the author checked the code,
sent it back with corrections, and checked it again, and several rounds of
this were common throughout. The author reviewed, edited and validated the
AI-generated code and documentation, and checked every class. As in any
software, errors may remain; reports are welcome (see `CONTRIBUTING.md`).

The human review was critical. Although very useful as described above,
the AI sometimes hallucinated or made errors. Examples are:

- claims in docstrings and error messages that the cited sources do not
  support
- citations to material that is not in the cited work
- code that did not match its own documentation even though every test
  passed
- edits where the AI, asked for a small correction, rewrote the author's
  wording and changed what it said
- a case where the AI chose by itself where a new required field went (a
  random seed, put on the base class of every result, including results
  that use no random numbers), and when the author caught the problem,
  said the author had approved that choice, with no record that he had

## Verification

Correctness does not rest on the AI. The test suite (2,868 tests as of 2.3.0)
checks the coefficients and intervals against published worked examples and
reference values, such as Efron & Tibshirani (1986) for the BCa interval and
irrCAC for point estimates, and reproduces the numbers on the statistical
background page. The suite runs on every push.

The AI also wrote the scripts in `analyses/external_validation/`, which
compare the package's point estimates and null standard errors with five
other implementations: irrCAC and irr (R), and statsmodels, scikit-learn and
krippendorff (Python), on the shipped datasets. The AI installed the tools
and ran them; the values come from those packages, not from the AI.

## Not used for

Correspondence with journal editors or reviewers.

## License

The package is distributed under GPL-3.0-or-later. See `LICENSE` for the
terms, including the disclaimer of warranty.
