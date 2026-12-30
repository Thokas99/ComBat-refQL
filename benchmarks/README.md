# Benchmarks

`run.R` times `combat_ref_ql()` and checks that a change did not alter its
results. It needs `devtools` and loads the package from the source tree.

Run from the package root, once before a change and once after it:

```sh
Rscript benchmarks/run.R baseline
# edit the code
Rscript benchmarks/run.R compare
```

An optional second argument runs one case only, for example
`Rscript benchmarks/run.R compare large`.

| Case | Data | Genes x samples | Batches |
|------|------|-----------------|---------|
| `gfrn` | bundled GFRN subset | 1,000 x 47 | 3 |
| `small` | simulated, fixed seed | 2,000 x 24 | 2 |
| `medium` | simulated, fixed seed | 10,000 x 48 | 4 |
| `large` | simulated, fixed seed | 20,000 x 48 | 4 |

All cases use the default automatic reference selection.

`baseline` saves timings and results to `benchmarks/.cache/baseline.rds`, which
Git ignores. With a case name it replaces that case and keeps the others.

`compare` prints seconds per stage before and after, and the speed-up (before
divided by after). `total` is the package's own timer and `wall` is the elapsed
time of the whole call. It exits with a non-zero status unless all of these
match the baseline:

- the adjusted counts, which must be identical;
- `model`, the batch-contrast table, `gene_status` and the
  correction-confidence table, whose non-numeric values must be identical and
  whose numbers must agree to 1e-10 (absolute below magnitude 1, relative above
  it).

It does not check the other diagnostic tables.

Each case is timed three times and the run with the lowest wall time is
reported. In two runs of the same code, stages longer than 0.1 s differed by up
to about 12%. Do not trust a speed-up of that size without repeating the runs.

## Measured times

AMD Ryzen AI 7 450 (16 threads), 28 GiB RAM, Linux 7.0.0, R 4.6.2,
edgeR 4.10.7, limma 3.68.5, reference BLAS and LAPACK 3.12.1. Seconds:

| Stage | gfrn | small | medium | large |
|-------|-----:|------:|-------:|------:|
| preparation | 0.002 | 0.002 | 0.008 | 0.016 |
| normalization | 0.008 | 0.009 | 0.075 | 0.141 |
| reference | 0.088 | 0.074 | 0.741 | 1.177 |
| preliminary_ql_fit | 0.060 | 0.069 | 0.529 | 1.030 |
| dispersion | 0.272 | 0.399 | 3.548 | 6.992 |
| final_ql_fit | 0.033 | 0.045 | 0.421 | 0.922 |
| contrast_moderation | 0.070 | 0.062 | 0.979 | 1.980 |
| mapping | 0.050 | 0.016 | 0.232 | 0.470 |
| diagnostics | 0.074 | 0.144 | 1.249 | 3.891 |
| total | 0.660 | 0.823 | 7.787 | 16.626 |
| wall | 0.662 | 0.825 | 7.795 | 16.638 |

## Where the time goes

The figures below come from `Rprof(line.profiling = TRUE, gc.profiling = TRUE)`
on one profiled call of the large case (17.96 s sampled, 0.02 s interval). They
include the garbage collection triggered by each line.

### Inside edgeR: 8.0 s (45%)

These times can only be reduced by calling edgeR differently, which changes the
method.

| edgeR call | Called from | Seconds |
|------------|-------------|--------:|
| `estimateDisp` | `estimate_batch_dispersion()`, `R/estimate-batch-dispersion.R` | 4.44 |
| `glmQLFit`, preliminary and final | `fit_ql_model()`, `R/fit-ql.R` | 1.96 |
| `glmQLFit`, one per batch | `select_reference()`, `R/select-reference.R` | 1.36 |
| `normLibSizes` | `normalize_counts()`, `R/prepare-inputs.R` | 0.26 |

### Optimization targets in this package

Ranked by measured time.

1. **Gene lookup by name**, `make_result_tables()` in `R/build-result.R`:
   2.76 s (15%). Two `vapply` loops index the list `gene_confidence[[gene]]` for
   every gene, and each lookup searches the names linearly. One pass of such
   lookups on its own took 0.14, 0.62 and 2.40 s for 10,000, 20,000 and 40,000
   genes, so the cost is quadratic in the number of genes.
2. **Per-gene contrast covariance**, `contrast_covariance()` in
   `R/glm-information.R`: 1.98 s (11%). An R loop over genes, run once per
   non-reference batch.
3. **Batch dispersion optimization**, `estimate_batch_dispersion()` in
   `R/estimate-batch-dispersion.R`: 1.70 s (9.5%), of which 1.68 s is inside
   `stats::dnbinom`, evaluated on the whole batch at each step of
   `stats::optim`. There is little R overhead to remove, and changing the
   number of evaluations can change the estimates.
4. **Per-gene data-frame split**, `make_result_tables()` in `R/build-result.R`:
   1.22 s (6.8%), in `split(confidence, confidence$gene)` and the `lapply` over
   its result.
5. **Per-gene leverage**, `effective_residual_information()` in
   `R/glm-information.R`: 1.22 s (6.8%). An R loop over genes.

`solve()` accounts for only 0.78 s across targets 2 and 5, so a faster solver
alone would gain little; the rest is the per-gene R code around it.

Count transport (`transport_counts()`, 0.60 s) is not a priority.
