# ClrAttention

The 2007 CLR method (context likelihood of relatedness) read as attention and extended to a random walk over genes. R package `clr` in `R/` and `src/`; analyses in `analysis/`.

## Working rules
- **Bring in an Opus reviewer (high effort) without being asked** when choosing a method, a statistical test or a design, and when reading new results. Do it before building, not after something fails. Routine code, figures and document checks go to Sonnet.
- **B. subtilis is sealed.** Do not open, download or score its truth tables or expression files until the principal investigator releases it.
- **Frontier methods: no clipping, no limit on partners. Legacy methods (CLR 2007, original aCLR) never change.** They keep clipping and the top 50 (`clip = TRUE`, `softmax_cap = 50`).
- **Run the package tests before committing any change to `R/` or `src/`.** `tests/testthat/test-methods.R` holds the checks shared by all methods and the frozen legacy results; add each new method to it.
- **No post-hoc selection.** A choice made after seeing scores is labelled as such and not adopted on that basis.
- **Plain names.** Spell out acronyms; describe method arms in words; say "attention width", not "temperature".
- **Jobs** go through the resource-aware scheduler: put job files in `jobs_pc/sched/` with `# mem:` and `# cpus:` lines (`tools/scheduler.sh`). `jobs_pc/queue/` belongs to the old runner and is not read.
- Commit and push each tested change on `accuracy-review`, and record finished work in `docs/STATUS.md`.

## Where to look
| File | What it holds |
|---|---|
| `docs/STATUS.md` | What has been done and what is open. Start here. |
| `docs/plans/next_steps.md` | Planned steps and their triggers |
| `docs/plans/` | One plan or results note per study |
| `docs/preregistration_*.md`, `docs/plans/*_DRAFT.md` | Frozen and draft preregistrations |
| `docs/whitepapers/paper.md`, `supplement.md`, `methods.md` | The paper draft |
| `CITATION_LOG.md` | Decisions and citations |
| `PORT_NOTES.md`, `NEWS.md` | How the package relates to the 2007 code, and what changed |
| `docs/COMPUTE_CONSTRAINTS.md`, `HANDOFF_crayon.md` | Machine setup (the handoff's job-runner sections are out of date) |
| `docs/disk_budget.md` | Added storage and what can be deleted |
