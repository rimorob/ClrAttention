# Truth inventory: what is used, what is unused, and why it is kept

Updated 1 January 2027, before any held-out scoring. To be updated when the held-out scoring is finished. "Used" means at least one method has been scored against it; after that it can no longer give an unbiased test. Counts marked * are unverified.

## 1. Unused, assigned to the held-out test (`docs/plans/heldout_plan_DRAFT.md`)

These all become used in one go when the plan is scored.

| Truth | Expression it is paired with | Kept for |
|---|---|---|
| *M. tuberculosis* binding (Minch 2015; 137 regulators) and overexpression response (Rustad 2014; 179) | 647 RNA-seq profiles | The pooled test: a distant bacterium |
| *P. aeruginosa* binding (Huang 2026; 170) | 1,051 arrays | The pooled test: a relative of *E. coli* |
| Arabidopsis in vitro binding (O'Malley 2016; 345) | 915 arrays | The pooled test: a plant |
| *B. subtilis* SubtiWiki regulons and operons (**sealed**; count unknown) | 269 arrays | The pooled test: a distant bacterium with curated regulons, as in *E. coli* |

## 2. Unused, assigned to the human and mouse replication group (estimates only)

| Truth | Expression | Kept for |
|---|---|---|
| T-cell binding, ChIP-Atlas* | CD4 T-cell Perturb-seq | Does it carry over to primary human cells from another laboratory? |
| GM12878 binding, ENCODE (156 targets) and factor knockdowns, GSE50588 (59) | GEUVADIS, 462 profiles | Does it work when the variation is natural differences between people? |
| Mouse embryonic stem cell binding, ChIP-Atlas (at least 167)* | Factor-induction bank | A second mammal. New expression only: this truth source was already used with single-cell data |

CollecTRI, proposed as the main truth for the T cells, has already been used on other human datasets, so there only the expression is new.

## 3. Kept for a later replication in *B. subtilis*

| Expression | Truth | Kept for |
|---|---|---|
| PY79 arrays (GSE67023; 268 or 403 samples*) | the same SubtiWiki truth | Does the *B. subtilis* result repeat in another strain? |
| RNA-seq compendium (782 samples) | the same SubtiWiki truth | Does it repeat on another platform? |

The truth is used once section 1 is scored, so these test repeatability and are not new independent evidence.

## 4. Found in the surveys, never used, with no assigned purpose

| Truth | Why it is not in the plan | Could serve as |
|---|---|---|
| Fly and worm binding, modERN (605 and 356 factors) | No suitable expression set chosen; assigning peaks to genes is uncertain | The best remaining source for a future test on new organisms |
| Yeast binding, Rossi 2021 (about 400 proteins), with the Hackett 2020 induction profiles | Yeast is a development organism; most of the proteins are not sequence-specific factors | A new truth for a development question, such as the yeast weakness of unit width |
| *P. aeruginosa* response regulators, Trouillon 2021 (about 51)* | Too few regulators | A descriptive check beside the *P. aeruginosa* result |
| Arabidopsis, ConnecTF (423 factors) | May overlap the O'Malley truth | A second Arabidopsis truth that includes perturbations |
| Human embryonic stem cell binding, ENCODE H1 (63 targets), with an overexpression atlas | Overexpression changes the cell type | Low priority |
| *C. glutamicum*, CoryneRegNet* | Many links come from arrays likely to be in its own expression set | Only if *B. subtilis* shows that this kind of overlap matters little |

## 5. Already used

- ***E. coli*:** RegulonDB, with M3D and EcoMAC; *E. coli* complexes.
- **Yeast:** DREAM5 network 4, Complex Portal yeast, CYC2008, with the DREAM5 and Kemmeren expression.
- **Human:** DoRothEA, CollecTRI, CORUM, Complex Portal human, with K562, HepG2, RPE1 and Jurkat.
- **Single-cell benchmarks (BEELINE):** matched ChIP-Atlas binding.

Used truths are still fine for development and for describing behaviour, but not for a claim of held-out performance.

## 6. What will be left after the held-out scoring

- **For a new test on new organisms:** fly and worm only, and they need an expression set first.
- **For replication:** the human and mouse group (if not yet scored) and the two further *B. subtilis* expression sets.
- **For development questions:** the yeast binding truth.

A method changed after the held-out result could therefore be tested afresh on fly or worm only. That is the main reason to score the four organisms once, with final methods.
