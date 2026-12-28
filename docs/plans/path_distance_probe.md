# Can a pair's network distance (1 step, 2 steps, more) be read from the scores? (28 Dec 2026)

Exploratory probe of an idea from the principal investigator; simulations and expression data only, no truth table opened; not independently reviewed; no method adopted. Code `analysis/all_partners/ap_path_distance_sim.R`, `ap_pathway_pc_sim.R`, `ap_pls_sim.R`, `ap_path_distance_real.R`; outputs `results/all_partners/path_distance/`.

**Idea.** Strength multiplies along a path, so distance goes with minus the log of the squared correlation. Bin each pair as 1, 2 or more than 2 steps; pathways out of a gene are components of its neighbourhood.

**Simulated networks** (linear, 300 to 600 genes, 300 to 500 samples; averages of 2 or 3 networks). Chance that a true 1-step pair outranks a true 2-step pair (0.5 = coin flip); noise = share of measured variance that is measurement noise. Network sizes differ between scripts.

| Regulators per gene, noise | Strength alone | Best single intermediate | Decline along principal-component pathway | Network deconvolution | Partial least squares |
|---|---|---|---|---|---|
| One, 0% | 0.90 | 1.00 | 0.90 | 0.90 | 0.88 |
| One, 40% | 0.88 | 0.94 | 0.84 | 0.84 | 0.82 |
| About two, 0% | 0.77 | 0.84 | 0.82 | 0.81 | 0.87 |
| About two, 40% | 0.76 | 0.80 | 0.80 | 0.78 | 0.78 |

Average precision for direct links against all other pairs:

| Regulators per gene, noise | Correlation | Network deconvolution | Partial least squares |
|---|---|---|---|
| One, 0% / 20% / 40% | 0.68 / 0.67 / 0.61 | 0.71 / 0.64 / 0.56 | 0.58 / 0.46 / 0.34 |
| About two, 0% / 20% / 40% | 0.29 / 0.27 / 0.23 | 0.41 / 0.39 / 0.32 | 0.49 / 0.34 / 0.26 |

Partial least squares: each gene's own expression as the response, all other genes as predictors, components by 5-fold held-out error (1 to 8), absolute coefficient averaged over the two directions.

**Noise mimics direct links.** Measured noise in the intermediate gene makes a true 2-step pair look stronger than the product of its steps: median ratio 1.0, 1.5 and 2.7 at 0%, 20% and 40% noise (one regulator).

**Real data** (M3D, yeast DREAM5, K562; 100 genes each). Strength minus the best 2-step product has one peak, not three. Almost no partner in the top 200 is explained by a single intermediate (0 to 2%). Either noise or many parallel paths would do this.

**Earlier work.** Partial least squares on signalling data: Janes et al. 2004 (10.1089/cmb.2004.11.544), 2005 (10.1126/science.1116598); both predict cell responses, not gene-gene links. On gene networks: Pihur, Datta and Datta 2008 (10.1093/bioinformatics/btm640), Tenenhaus et al. 2010 (10.1109/TCBB.2008.87), PLSNET, Guo et al. 2016 (10.1186/s12859-016-1398-6; reports beating the DREAM4 and DREAM5 winners). Abstracts read only.

**Limits.** Simulations have no complexes, growth-rate programme or unmeasured regulator activity. Members of a complex explain one another, so any method that removes indirect links may hurt co-membership.
