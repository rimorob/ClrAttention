# Arabidopsis DAP-seq truth: peak-to-gene rule (proposal, not frozen)

## 1. Criteria and candidate grid (fixed before any candidate rule was counted)

Only truth structure and labels are used. No arm or method output exists for Arabidopsis, and none is computed here. The peak files and the gene annotation were opened only to count.

**Candidate grid.** Every combination is counted; none is dropped.
- Peaks per factor: the top 500, 1,000 or 2,000 by signal value (narrowPeak column 7), or all peaks in the published set (experiments with fraction of reads in peaks at least 5%).
- Window, summit position relative to the transcription start of the gene (strand-aware; negative = upstream): -1,000 to 0 (the draft's rule: "the transcription start lies within 1 kb downstream of the summit"); -2,000 to +500 (wide); -500 to +100 (core promoter).
- Assignment: any gene whose start lies in the window, or only the nearest such gene.
- Non-specific regions: none removed, or summits removed where peaks of more than 25% of factors fall within 200 bp.
- Reference row: the published target-gene lists.

**One experiment per factor.** Native genomic DNA ("col") is preferred to the amplified, methylation-free library ("colamp"), because native DNA keeps the plant's methylation, as in vivo. Among several experiments of the same kind, the one with the most peaks is used. A factor is identified by its gene identifier (AGI).

**Expression-side gene universe.** A gene is measured if at least one ATH1 probe set maps to it and to no other gene (GEO GPL198 annotation, column AGI). Only measured genes can be regulators or targets. Self-edges are dropped. The evaluation universe is known regulators x genes with at least one known edge, unordered pairs, as for every other truth.

**Hard criteria (battery inclusion rule 6, on labels and counts only).**
1. TF-to-gene base rate at most 0.10.
2. At least 50 regulator blocks.
3. At least 20 co-membership groups (regulons of 5 to 500 genes).

**Target criteria (power and comparability).**
4. At least 100 regulators with at least 10 targets.
5. Base rate within the range of the other truths (1.0% to 5.3%: E. coli, yeast, M. tuberculosis, P. aeruginosa).
6. Median targets per regulator at most 500, so that a typical regulon is eligible as a co-membership group.

**Choice.** The draft's rule (top 1,000 peaks; window -1,000 to 0; any gene; no regions removed) was written before the peak file was opened. It is the primary rule if it meets criteria 1 to 6. If it does not, the primary rule is the candidate that meets all six with the fewest added steps (simplest first: fewer peaks before window changes, before nearest-gene assignment, before region removal).

**Pre-declared sensitivity rule.** Top 500 peaks per factor, same window, nearest gene only: a stricter truth that tests both density and peak-to-gene ambiguity at shared (bidirectional) promoters.

Section 1 was committed (its own commit) before the grid below was counted. Code: `analysis/arabidopsis_truth/at_truth_grid.py` (truth), `at_comembership_counts.py` (co-membership universe) and `at_expression_check.py` (expression); tables: `results/arabidopsis_truth/`.

## 2. Sources and structure

| Item | Value |
|---|---|
| Truth source | Plant Cistrome Database (O'Malley et al. 2016, Cell 165:1280), "Peaks in narrowPeak format" and "Target genes", both restricted by the authors to experiments with fraction of reads in peaks at least 5% (78 MB and 10 MB archives, SHA-256 in `data/arabidopsis/dapseq_raw/SHA256SUMS`). Raw reads: GEO GSE60141 (936 samples, verified). The site asks for citation of the paper; no other licence is stated. ConnecTF redistributes the same experiments (not downloaded; UNVERIFIED) |
| Experiments | 568, for 387 distinct factors in 46 families (verified). 349 factors use a native-DNA experiment and 38 an amplified one |
| Peaks per chosen experiment | median 5,744 (quartiles 2,598 and 10,791; range 202 to 33,768); 35 factors have fewer than 1,000 peaks and keep all of them under a top-1,000 rule. Every peak is 200 bp around a summit |
| Published lists | The draft's median of 7,185 is the union over a factor's experiments (reproduced). One experiment per factor: 4,691 before mapping and 3,443 after; base rate 20% |
| Gene starts | Ensembl Plants TAIR10 assembly, Araport11 gene models, 27,628 protein-coding genes on chromosomes 1 to 5 |
| ATH1 mapping (GEO GPL198, column AGI) | 22,810 probe sets: 64 controls, 1,209 without a gene, 979 mapping to more than one gene (dropped), 20,558 mapping to exactly one gene. 20,349 genes measured; 205 of them have two or more such probe sets (collapse rule: section 5). 42 of the 387 factors are not measured, leaving 345 possible regulators |
| Shared ("hyper-bound") regions | Summits where peaks of more than 25% of factors fall within 200 bp: 0.26% of all peaks (0.09% at 50%). Removing them changes no count below by more than 0.3%, so DAP-seq on naked DNA shows almost no such regions |
| Summit position (top 1,000 peaks, relative to the nearest gene start) | 23% within -1,000 to 0; 19% within 0 to +500; 44% more than 1 kb from the nearest start in either direction. Peak density per bp is as high just downstream of the start (+100 to +500) as just upstream |

## 3. Candidate rules (regulators measured on ATH1; universe = regulators x genes with a known edge)

All 49 rows are in `candidate_rules.csv`. Shared-region removal is omitted here because it never changes a count materially. Every rule leaves 345 regulators, of which 345 have at least 5, 10 and 20 targets (344 or more in every row).

| Peaks per factor | Window (summit relative to gene start) | Assignment | Targets per regulator, median (quartiles) | Known genes | Base rate | Co-membership groups (5 to 500 genes) | Meets 1 to 6 |
|---|---|---|---|---|---|---|---|
| published lists | | | 3,443 (1,756 to 5,846) | 20,293 | 20.3% | 16 | No (fails 1, 3, 5, 6) |
| all | -1,000 to 0 | any gene | 1,160 (550 to 2,283) | 20,029 | 8.1% | 75 | No (fails 5, 6) |
| all | -500 to +100 | any gene | 782 (374 to 1,516) | 19,951 | 5.6% | 119 | No (fails 5, 6) |
| 2,000 | -2,000 to +500 | any gene | 992 (895 to 1,095) | 19,902 | 4.8% | 32 | No (fails 6) |
| 2,000 | -1,000 to 0 | any gene | 393 (290 to 508) | 17,687 | 2.2% | 250 | Yes |
| 1,000 | -2,000 to +500 | any gene | 518 (470 to 568) | 18,933 | 2.7% | 139 | No (fails 6) |
| 1,000 | -2,000 to +500 | nearest gene | 415 (377 to 450) | 17,859 | 2.3% | 324 | Yes |
| **1,000 (primary, the draft's rule)** | **-1,000 to 0** | **any gene** | **210 (153 to 263)** | **14,441** | **1.47%** | **345** | **Yes** |
| 1,000 | -1,000 to 0 | nearest gene | 193 (140 to 241) | 13,804 | 1.40% | 345 | Yes |
| 1,000 | -500 to +100 | any gene | 140 (92 to 192) | 12,066 | 1.23% | 345 | Yes |
| **500 (sensitivity)** | **-1,000 to 0** | **nearest gene** | **98 (71 to 123)** | **9,767** | **1.02%** | **345** | **Yes** |
| 500 | -500 to +100 | nearest gene | 67 (41 to 90) | 7,684 | 0.92% | 345 | No (fails 5) |

Comparison truths (positives per regulator, base rate): E. coli RegulonDB strong and confirmed 20 (1.0%, M3D and EcoMAC); yeast DREAM5 network 4 gold standard 33 to 35 (1.8%); M. tuberculosis binding 46 (1.9%) and overexpression 49 (1.9%); P. aeruginosa binding 234 (5.3%); human DoRothEA A-B 30 to 36 (1.4 to 1.5%). The primary rule gives 210 per regulator (mean) at 1.47%: as dense per regulator as P. aeruginosa, at the base rate of the yeast and human truths, because the Arabidopsis known-gene set is large.

## 4. Chosen rule

**Primary (proposed):** one experiment per factor (native DNA preferred, then most peaks); the top 1,000 peaks by signal; a target is any protein-coding gene whose start lies 0 to 1,000 bp downstream of the summit (summit 1 kb upstream of the start or at it); ATH1-measured regulators and targets only; self-edges dropped; no region removal. It is the draft's rule, written before the peak file was opened, and it meets criteria 1 to 6, so by section 1 it is the primary rule.

- 345 regulator blocks (all with at least 20 targets), 14,441 known genes, 72,404 positives of 4,922,460 pairs (base rate 1.47%), targets per regulator median 210 (quartiles 153 and 263).
- Co-membership: 345 regulons of 5 to 500 genes (median 210) over 14,374 genes; 4,830,911 positive pairs of 103,298,751 (4.7%; yeast complexes 1.0%, HepG2 DoRothEA regulons 18.8%). Regulons are redundant within families: 146 regulon pairs have Jaccard overlap at least 0.5 (95% within one family; 123 regulators involved); the 345 regulators come from 43 families.
- Edge list: `edges_primary_top1000_m1000to0_any.csv.gz` (72,416 directed edges; SHA-256 of the uncompressed file f5f5294e...dadb9).

**Pre-declared sensitivity:** top 500 peaks, same window, nearest gene only: 345 regulators, 9,767 known genes, 33,613 positives (1.02%), median 98 targets (71 to 123), 345 co-membership groups over 9,615 genes (2.5% positive pairs). Edge list `edges_sensitivity_top500_m1000to0_nearest.csv.gz` (SHA-256 deb6623a...c4aa).

## 5. Expression side (AtGenExpress, GPL198)

- **31 series, 915 arrays, one platform (ATH1, GPL198), every array with a CEL file on GEO (verified).**
- **No super-series and no double counting.** None of the 31 is a GEO super-series. The 915 GEO sample accessions are distinct, no two arrays share a CEL file name or title, no two deposited tables are identical, and the highest correlation between any two arrays (log2 signal) is 0.983, between replicates of one condition. The 2012 hormone series (GSE39384, GSE39385) do not repeat the 2006 hormone series. The open item is resolved: 915 independent arrays in 31 series. One deposited table (GSM967135) has corrupt values; its CEL file is what would be used.
- **Structure:** abiotic stress and light, 12 series, 322 arrays (the stress series share one control series, GSE5620); development and tissue atlas, 6 series, 237; hormone, chemical and genotype, 8 series, 204; pathogen and elicitor, 5 series, 152. Mostly Col-0, shoots and roots sampled separately in the stress series; replicate pairs are common (published profiles, no averaging, as in section 3 item 2 of the battery).
- **Gene universe:** 20,349 measured genes. Proposed collapse for the 205 genes with two or more unique probe sets: average of their RMA log2 values (PI decision).
- **Independence:** DAP-seq binds a library of Col-0 genomic DNA in vitro, so the truth uses no expression; GSE60141 contains no arrays, so rule 6(v) holds by construction. Disclosed: gene starts come from Araport11 models, built partly from RNA-seq of other experiments (not these arrays); two series perturb factors (GSE5697, hormone mutants; GSE5699, ARR21 overexpression), which is not leakage because the truth is not expression-derived.
- **RNA-seq alternatives** (Expression Atlas collections; UNVERIFIED counts) are not clearly better: many laboratories and protocols, a new processing path, and no gain in independence. Not pursued.

## 6. Inclusion verdict and power input

Against rule 6 of the battery: (i) 915 profiles, at least 100; (ii) 345 regulator blocks, at least 50; (iii) 345 co-membership groups, at least 20; (iv) base rate 1.47%, at most 10%; (v) holds by construction; (vi) holds (in vitro binding). **Arabidopsis passes under the proposed rule and under the sensitivity rule.** The organism stratum then has three datasets.

Power input for the addendum (not re-run here): **n = 915 profiles, N = 345 regulator blocks** (the addendum assumed 300). If the PI blocks by family instead (section 7), N = 43, below the floor of 50.

## 7. Open items for the PI

1. Accept the primary rule and the sensitivity rule (or the alternative that keeps the downstream peaks: top 1,000, -2,000 to +500, nearest gene, which also meets all six criteria).
2. Block unit: regulator (345, as for every other truth) or family (43). Family redundancy is real (146 near-duplicate regulon pairs).
3. Native-DNA experiment preferred over amplified where both exist: accept or reverse (38 factors have amplified data only).
4. Collapse rule for the 205 genes with several unique probe sets (average proposed) and whether an expressed-gene filter applies (decision 12).
5. Compute (decision 12): 20,349 genes and 103 million co-membership pairs, 24 times the HepG2 co-membership universe; a smoke run must declare memory before freeze.
6. Download the 915 CEL files (about 4 to 8 GB, UNVERIFIED size) and build the RMA matrix at freeze.
