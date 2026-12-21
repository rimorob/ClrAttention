# B. subtilis held-out test: label-free power audit

Status: working note for the PI. No B. subtilis expression data, regulon table, gold standard or SubtiWiki edge file was downloaded, opened or scored. Only titles, abstracts, public summary numbers and one open-access paper's text (read for counts only) were used. Numbers that come from memory are marked **[memory, unverified]**; numbers that could not be found are marked **[not verified]**.

## 1. What was checked in the repository first

B. subtilis is mentioned only as a reserved, untouched dataset: `docs/STATUS.md` (standing PI decision "B. subtilis data held in reserve"), and the plans `fable_ideation.md`, `pi_local_vs_global_tension.md`, `nested_cv_width_plan.md`, `complex_confirm_design.md`, and several plans that say "B. subtilis untouched". `complex_confirm_design.md` records that Complex Portal has no file for B. subtilis (taxon 224308: not found); SubtiWiki complexes were marked [verify]. No sealed arrangement was changed.

## 2. Public numbers that could be verified

| Item | Number | Source |
|---|---|---|
| Natural candidate compendium: B. subtilis 168 (strain BSB1) tiling-array transcriptome | 269 hybridizations, 104 conditions; about 85 percent of annotated coding sequences expressed in at least one; 2,935 promoters grouped into sigma-factor regulons; GEO series GSE27219 (plus GSE27303, GSE27419, GSE27652 listed by a search summary) | Nicolas P, et al. (2012) Condition-dependent transcriptome reveals high-level regulatory architecture in Bacillus subtilis. Science 335(6072):1103-1106. doi:10.1126/science.1206848 (abstract via PubMed 22383849); GEO accession confirmed in Arrieta-Ortiz et al. below |
| Second public B. subtilis array set (strain PY79) | 403 samples, 38 experimental designs, 4,002 protein-coding genes; GEO GSE67023 | Arrieta-Ortiz ML, et al. (2015) An experimentally supported model of the Bacillus subtilis global transcriptional regulatory network. Mol Syst Biol 11(11):839. doi:10.15252/msb.20156236; open access PMC4670728 |
| Public prior network size (an inference paper's input, as reported in its text) | 3,040 experimentally supported TF-to-gene interactions from SubtiWiki, involving 1,874 genes; 50 transcription factors with at least 10 known targets; inferred network 215 transcription factors, 3,086 protein-coding genes | same paper (counts as extracted from the text; the paper's own total count of prior regulators was not stated in what was read) |
| Independent expression compendium, RNA sequencing | 782 curated samples (from 2,340 candidates), 142 data-driven modules | Expanding the iModulon Knowledgebase for Bacillus subtilis, bioRxiv 2025, doi:10.1101/2025.09.29.679290 (numbers from a search summary, not read in full; authors not recorded) |
| Earlier use of the Nicolas compendium | 269 profiles, 104 conditions, 83 data-driven modules | Rychel K, Sastry AV, Palsson BO (2020) Machine learning uncovers independently regulated modules in the Bacillus subtilis transcriptome. Nat Commun 2020, doi:10.1038/s41467-020-20153-9 (search summary; volume and page not recorded) |
| SubtiWiki size, September 2021 | 6,121 genes (protein and RNA coding), 2,271 operons, 8,355 references | SubtiWiki 2021 update (PMC8728116; authors and exact title not recorded from the search summary) |
| SubtiWiki software rebuild | Rebuilt database with a documented programming interface (API); no regulon count in the abstract | A new framework for SubtiWiki, the database for the model organism Bacillus subtilis, bioRxiv 2024, doi:10.1101/2024.09.10.612211; Nucleic Acids Res 53(D1):D864 (2025) |
| A computational (not curated) regulon reconstruction | Regulons for 129 transcription factors and 24 regulatory RNA families | Leyn SA, et al. (2013) Genomic reconstruction of the transcriptional regulatory network in Bacillus subtilis. J Bacteriol (PubMed 23504016). This is a different resource; do not use it as the SubtiWiki count |

## 3. What could not be verified

- The number of regulators (regulons) in the current SubtiWiki release. No public abstract states it. **[not verified]** From memory the curated set has on the order of 200 to 300 regulators including sigma factors **[memory, unverified]**. The only verified anchor is the 2015 prior: 3,040 edges, 50 regulators with at least 10 targets.
- How many regulators would remain after the project's own rules (at least one known target among genes present in the chosen compendium; sigma-factor decision; same-operon removal). This can be counted only by opening the sealed table. For planning, N (regulator blocks) is treated as a range of 50 to 200.
- The gene-level normalised table format of the Nicolas data (the BaSysBio site lists supplementary tables; a search summary named a Jouy-en-Josas page). Not opened. **[not verified]**
- Sample counts of the spent yeast and Kemmeren compendia are from memory only (about 536 arrays for the DREAM5 yeast set; about 1,500 deletion-strain profiles for Kemmeren) **[memory, unverified]**; the repository files were not re-read for this note. M3D (466 replicate-averaged experiments) and EcoMAC (2,198) are from the project.
- The abstract of the 2024 rebuild and the 2025 iModulon preprint were not read in full (the website returned a rate-limit error).

## 4. Which compendium is the natural held-out expression set

The Nicolas et al. (2012) BSB1 compendium (GSE27219): one laboratory, one platform and one strain, 104 deliberately diverse conditions (growth phases, stresses, sporulation, nutrient shifts), widely reused, public, and independent of the label sources (the sigma-factor regulons it defines are a separate, possible truth source, see the draft pre-registration). The PY79 set (GSE67023) is a second, different-strain dataset; pooling the two would mix strains and platforms and break "identical preprocessing to the other organisms", so it is better kept as a second, later replication. The RNA-sequencing compendium (782 samples) pools many laboratories and would be a different kind of data from the other six datasets.

Sample count against the spent datasets: 269 arrays is below M3D (466) and far below EcoMAC (2,198) and, from memory, yeast and Kemmeren. If replicates are averaged per condition (as M3D is), the effective count falls to about 104 profiles, roughly one quarter of M3D. So this is the smallest-sample dataset of the series, and a lower signal-to-noise ratio is expected. This is a risk for the point estimate, not for the interval below (see section 5).

## 5. Implied precision

The bridging check's bootstrap resamples only the truth (whole regulators or whole truth groups). Its intervals therefore measure how much the score depends on which regulators were labelled. They do not measure noise from having only 104 to 269 expression profiles. The real uncertainty on B. subtilis is larger than the numbers below. Standard error is scaled as 1/sqrt(N) from each spent dataset's own regulator count, an assumption (it ignores that the effect of labels per regulator also matters).

Expected half-width of the 95 percent interval of the regret, median over datasets (from the bridging check):

| N regulators | 25 | 50 | 100 | 200 |
|---|---|---|---|---|
| all six datasets | 0.175 | 0.124 | 0.088 | 0.062 |
| yeast and Kemmeren only | 0.316 | 0.223 | 0.158 | 0.112 |

Minimum detectable difference in log Q (80 percent power, one-sided alpha 0.05, 2.49 x standard error), A1 as primary, scaled from the six spent datasets (minimum, median, maximum over datasets); per-dataset values in `results/bridging_check/mdd.csv`:

| Comparator | N = 50 | N = 100 | N = 150 | N = 200 |
|---|---|---|---|---|
| CLR 2007 (A3) | 0.31, 0.48, 0.70 | 0.22, 0.34, 0.49 | 0.18, 0.28, 0.40 | 0.16, 0.24, 0.35 |
| registered local, registered read-out (A4) | 0.14, 0.29, 0.43 | 0.10, 0.21, 0.30 | 0.08, 0.17, 0.25 | 0.07, 0.15, 0.21 |
| registered local, symmetrised-log (A5) | 0.25, 0.33, 0.52 | 0.18, 0.23, 0.37 | 0.15, 0.19, 0.30 | 0.13, 0.16, 0.26 |
| unit temperature, clipped (A2) | 0.03, 0.04, 0.15 | 0.02, 0.03, 0.10 | 0.02, 0.02, 0.09 | 0.02, 0.02, 0.07 |

(Differences of 0.1 in log Q are about 10 percent.) A5 as primary was not tabulated separately in the bridging check; its comparisons against A4 and CLR will have similar order.

Worked power check, assuming the spent-dataset advantage over CLR carries over: A1 beat CLR by 0.33 (yeast) and 0.56 (Kemmeren) in log Q. With N = 100 the standard errors scale to about 0.14 and 0.20, giving approximate power 75 percent (yeast-sized effect) and 88 percent (Kemmeren-sized effect). With N = 50 power falls to about 50 and 63 percent. (Own arithmetic from the tests table: power = Phi(effect / SE - 1.645).)

## 6. What the test can and cannot resolve

Can resolve:
- Whether a primary arm beats CLR 2007 by a large margin (about 0.2 to 0.5 in log Q, depending on N), with reasonable power only if N is near 100 or more.
- Whether the registered read-out change (unit temperature unclipped versus clipped) matters: it cannot be separated from zero at any N here, and the spent data already put it under 3 percent per axis, so it stays descriptive.
- A large failure: a comparator ahead of a primary by more than the MDD (about 0.1 to 0.35 in log Q).

Cannot resolve:
- "Within 5 percent of the best arm". The expected half-width of the regret interval is about 0.09 (N = 100), 0.12 (N = 50) over all datasets, and 0.16 to 0.22 in the harder yeast/Kemmeren pattern. Success is therefore not defined as within 5 percent.
- Small differences between A1 and A5, or between either and A4 (MDD 0.1 to 0.3 at N around 100).
- Any claim of equivalence from a non-significant result. Failing to reject "comparator is not better" is not evidence that the arms are equal.
- Effects of the small number of expression profiles. The bootstrap does not see them.
- Whether the temperature optimum is organism-dependent in B. subtilis: one organism gives one point.

If the usable N turns out near 50 (for example if only regulators with at least 10 targets count), the test can detect only a very large advantage over CLR (MDD 0.31 to 0.70) and should be described as an estimate, not a test.
