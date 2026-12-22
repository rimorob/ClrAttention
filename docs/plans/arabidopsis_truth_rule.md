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
