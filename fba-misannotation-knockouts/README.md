# fba-misannotation-knockouts data

Input data for a bioinformatics evaluation task: debugging a draft constraint-based metabolic model against growth data. Everything here is synthetic.

- `model.xml`: a hand-written bacterial central-metabolism core model (101 reactions, 72 metabolites, 103 genes), written as SBML Level 3 with the FBC v2 package by cobra 0.29.1. Reaction, compound and gene IDs are random codes, and no reaction names are given. One reaction's direction annotation is deliberately wrong, and the maintenance reaction `ATPM` has a placeholder lower bound of 0.
- `media.csv`: uptake limits for each culture condition, written by the task author.
- `screen.csv`: growth/no-growth calls for deletion strains (all single-gene deletions in 8 conditions, plus 6 double deletions), simulated by flux balance analysis with the true model.
- `chemostat.csv`: carbon-limited chemostat uptake rates for two series, simulated with the true model, with 1% Gaussian relative noise added.

The generator is not published, because it contains the task's answers. The content is released under CC0 1.0 (https://creativecommons.org/publicdomain/zero/1.0/).

| file | sha256 |
|---|---|
| model.xml | 4e8ebde18940e249a26d1747380db45fa878ab8437323441f7f70f09411fc880 |
| media.csv | c9091c26131e414867a8947d99020ecce57f336dfbde953ce310e93bf8efb60d |
| screen.csv | c811fb792c9942f102272cfbeb9b141b235cd23bba943f2e2f479587c954f0b4 |
| chemostat.csv | 191b2986b03ac64c5c32daf03eaade04de48eb08a81b11032dc69ab48a628f9a |

The files are attached to the release `fba-misannotation-knockouts-v2`:
https://github.com/AtharvaTilewale/bio-assessment-data/releases/tag/fba-misannotation-knockouts-v2

Release `fba-misannotation-knockouts-v1` is an earlier version: its `media.csv` defined target condition T1 differently. The other three files are identical in v1 and v2.
