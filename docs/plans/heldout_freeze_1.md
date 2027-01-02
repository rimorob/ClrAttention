# First freeze of the held-out test

**Date:** 1 January 2027. Made before any *B. subtilis* truth or expression file was opened, and before any method was scored on any of the four organisms.

## What is frozen

| Item | Where |
|---|---|
| Plan | `heldout_plan_DRAFT.md`, commit 31a55cb, sha256 33f4ea9e089136d94efd54baf9645b582ef56bb0b53128fef61e0fa25cf5c4c5 |
| Scoring and reading code | `analysis/heldout/`, commit 657c28b; file by file in the manifest |
| Package | `clr` 0.3.0, source and installed files in the manifest; R 4.6.2 |
| File hashes | `heldout_manifest_freeze1.tsv` (311 data files, 56 code files), sha256 04e5ff49b60c4cc58de42d974dfb2cc1136bf8f8ebb17cec6e7f5e19d05f1b39 |
| Accessions and download addresses | `heldout_sources.tsv`; plan section 3; `arabidopsis_truth_rule.md` |
| Random seed | 20270101 |
| Settings | 1,000 bootstrap replicates; 20 half-samples; 9 steps; 10 effective partners (local width); attention width 1 (unit width); clusters at Jaccard 0.25 |
| Counts | `heldout_freeze_1_counts.csv` and the table below |

## Counts for the three organisms already counted

| Organism | Genes | Profiles | Regulators | Regulator clusters | Regulator-to-gene pairs | Base rate | Co-membership groups | Inclusion rule |
|---|---|---|---|---|---|---|---|---|
| *M. tuberculosis*, two truths united | 3,905 | 647 | 194 | 178 | 14,476 (6,317 and 8,753 singly) | 2.3% | 152 | passes |
| *P. aeruginosa* | 5,549 | 1,051 | 170 | 95 | 39,347 | 5.3% | 143 | passes |
| Arabidopsis | 20,349 | 915 | 345 | 132 | 72,404 | 1.5% | 345 | passes |

One *M. tuberculosis* gene that never varies is removed; this accounts for the one or two pairs fewer than in `heldout_cluster_counts.md`.

## Still open until the release

- ***B. subtilis*:** the SubtiWiki release (the latest one available on 1 January 2027), the file formats, the counts and the inclusion verdict. The rules for its files are in plan section 4, items 5, 7 and 8.
- **Included organisms** are named in the second freeze (`heldout_freeze_2.md`), with the final manifest (`heldout_manifest.tsv`).

## What may change before the second freeze

Only loader faults that stop a file being read, each logged in `heldout_run_log.md` with time and reason. No method, setting, truth rule or test may change.

## Next step

The principal investigator releases *B. subtilis* in writing. The release is then recorded in `heldout_run_log.md`, with its date.
