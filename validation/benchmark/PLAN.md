# Benchmark implementation plan

**Goal:** score batch-correction methods against known answers, as set out in
[DESIGN.md](DESIGN.md).

**Architecture:** four sourced R files and one runner. A *draw* (counts, batch,
group, truth) is made by `data.R`, corrected by `methods.R`, scored by `score.R`.
Each draw is saved on its own, so an interrupted run continues.

**Constraints:** nothing is added to the package. Third-party code and data are
downloaded at pinned versions into `validation/.cache/`. Final data needs
`--open-final`. No tuning.

**Review focus**

- Final data opened by accident: the runner stops without the flag.
- A method fails or returns missing values: recorded as refused, the run goes on.
- A constant normalisation offset counted as error: a shifted estimate scores 0.
- No discoveries at all: false discovery rate is 0, not missing.
- Interrupted run: finished draws are reused, never duplicated.

## Tasks

- [ ] **1. Scoring** (`score.R`, `check.R`).
  `score_fold_change(estimate, truth, use)` gives `error` and `slope`;
  `score_calls(p, truth)` gives `fdr`, `power`, `calls`;
  `score_batch_left(log, batch, group)` gives one ratio. `check.R` tests them on
  made-up data: perfect input scores 0, 1 and full power; erased input has slope
  0 and no power.
- [ ] **2. Data** (`data.R`). `load_seqc(sites)`, `truth_seqc(data)`,
  `draw_seqc(data, truth, level, i)`, `draw_planted(data, level, i, planted)`.
  Check the truth against C and D within sites and against TaqMan, both at least
  0.9, before anything is scored.
- [ ] **3. Methods** (`methods.R`). A named list; each entry takes a draw and
  returns `list(counts = )`, `list(log = )` or `list(model = )`.
- [ ] **4. Runner** (`run.R`). `Rscript validation/benchmark/run.R check|development|final`.
  Time one draw, then run development.
- [ ] **5. Results.** `results.tsv`, a session file, one figure and table on the
  validation page, and the correct NASA study numbers there.
- [ ] **6. Review** by a fresh reader, then the design of the new method.
