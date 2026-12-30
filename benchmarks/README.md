# Benchmarks

`run.R` times `combat_ref_ql()` and checks that a change did not alter its
results. It needs `pkgload` (installed with `devtools`) and loads the package
from the source tree,
recompiling any native code without debug flags. The two full real datasets also
need `SummarizedExperiment` (GFRN) and, on first use, a network connection.

Run from the package root, once before a change and once after it:

```sh
Rscript benchmarks/run.R baseline
# edit the code
Rscript benchmarks/run.R compare
```

The environment variable `REFQL_NTHREADS` (default 1) is passed to
`combat_ref_ql()` as `nthreads`. To check that the thread count does not change
the results, save the baseline with one thread and compare with more:

```sh
Rscript benchmarks/run.R baseline
REFQL_NTHREADS=4 Rscript benchmarks/run.R compare
```

An optional second argument runs one case only, for example
`Rscript benchmarks/run.R compare large`.

| Case | Data | Genes x samples | Batches |
|------|------|-----------------|---------|
| `gfrn` | bundled GFRN subset | 1,000 x 47 | 3 |
| `small` | simulated, fixed seed | 2,000 x 24 | 2 |
| `medium` | simulated, fixed seed | 10,000 x 48 | 4 |
| `large` | simulated, fixed seed | 20,000 x 48 | 4 |
| `gfrn_full` | GFRN, as in validation | 14,724 x 47 | 3 |
| `nasa` | NASA GeneLab, as in validation | 18,112 x 35 | 3 |

All cases use the default automatic reference selection. `gfrn_full` and `nasa`
use the pinned inputs and filtering of [validation](../validation/README.md),
loaded by the same functions, and share its download cache.
`prepare_validation()` renames the genes of these two cases to `g1` to `gN` after
filtering, so equal identifiers do not prove that the same genes were kept.

`baseline` saves timings, results and the environment to
`benchmarks/.cache/baseline.rds`, which Git ignores. The file is written after
each case, so a later failure keeps the finished ones. A run of all cases
replaces the whole file, and `compare` stops if a case is missing from it. With a
case name, `baseline` replaces that case and keeps the others, so their commit
and environment can differ. Both are stored with each case.

Each run prints and saves the Git commit and whether the tree was modified, the
R, edgeR and limma versions, the BLAS library, the CPU model, the number of
cores, `REFQL_NTHREADS`, and `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and
`RAYON_NUM_THREADS`.
`compare` warns when anything other than the commit and the modified flag differs
from the baseline.

`compare` prints seconds per stage before and after, and the speed-up (before
divided by after). `total` is the package's own timer and `wall` is the elapsed
time of the whole call. Each case is timed three times and the run with the
lowest wall time is reported. Between runs of the same code, `total` differed by
up to about 5%. Single stages often differed by 10 to 20%, and one 0.45 s stage
once took 0.86 s. Do not trust a speed-up of that size without repeating the
runs.

## Parity report

For every case, whether or not it passes, `compare` then prints:

- the selected reference batch before and after;
- whether dimensions and gene and sample identifiers are equal;
- whether reference-batch counts are exactly the input counts;
- whether all adjusted counts are non-negative integers;
- the number of changed counts and the largest change;
- the number of genes whose status or confidence label (in `gene_status`)
  changed, and the largest change in a confidence score (in the
  correction-confidence table);
- for `gfrn_full` and `nasa`, the raw and adjusted validation alignment metrics.

Values that cannot be computed because genes or rows no longer match are `NA`.
The largest score difference is also `NA` when a score changed between `NA` and a
number. If the adjusted counts do not have the dimensions of the input,
reference-batch invariance is `FALSE` and the alignment metrics are left out.

`compare` exits with a non-zero status if any adjusted count differs, if either
of the two validity checks fails, or if `samples`, `specification`, `model`,
`gene_status` or any table in `fit@diagnostics` (except `timing` and
`mapping$seconds`) differs. In those, non-numeric values and attributes must be
identical and numbers must agree to 1e-10 (absolute below magnitude 1, relative
above it). `NA` and `NaN` are not equal. A failed table is listed with its
largest numeric difference on that same scale, when numbers are what differ.

## Measured times

AMD Ryzen AI 7 450 (16 threads), 28 GiB RAM, Linux 7.0.0, R 4.6.2,
edgeR 5.0.1, limma 4.0.1, reference BLAS and LAPACK 3.12.1. Seconds with
`REFQL_NTHREADS` at 1:

| Stage | gfrn | small | medium | large | gfrn_full | nasa |
|-------|-----:|------:|-------:|------:|----------:|-----:|
| preparation | 0.002 | 0.002 | 0.009 | 0.016 | 0.011 | 0.012 |
| normalization | 0.008 | 0.009 | 0.073 | 0.146 | 0.100 | 0.092 |
| reference | 0.056 | 0.055 | 0.533 | 0.977 | 0.681 | 0.711 |
| preliminary_ql_fit | 0.039 | 0.061 | 0.541 | 1.052 | 0.497 | 0.741 |
| dispersion | 0.220 | 0.305 | 3.132 | 6.294 | 3.572 | 4.236 |
| final_ql_fit | 0.025 | 0.046 | 0.442 | 0.877 | 0.442 | 0.640 |
| contrast_moderation | 0.067 | 0.061 | 0.963 | 2.056 | 0.980 | 1.113 |
| mapping | 0.049 | 0.016 | 0.243 | 0.485 | 0.446 | 0.344 |
| diagnostics | 0.007 | 0.009 | 0.142 | 0.114 | 0.070 | 0.083 |
| total | 0.474 | 0.566 | 6.084 | 12.024 | 6.808 | 7.978 |
| wall | 0.476 | 0.568 | 6.091 | 12.051 | 6.825 | 7.994 |

Measured at commit `421c30c` with a clean tree and the three BLAS, OpenMP and
Rayon thread variables unset. Dispersion estimation is the largest stage on both
full real datasets (3.6 of 6.8 s on GFRN, 4.2 of 8.0 s on NASA GeneLab).

### Threads for the QL fits

The same commit with `REFQL_NTHREADS` at 1, 4 and 8. Seconds:

| Case | Stage | 1 | 4 | 8 |
|------|-------|--:|--:|--:|
| large | total | 12.02 | 10.46 | 10.32 |
| large | preliminary_ql_fit | 1.05 | 0.37 | 0.33 |
| large | final_ql_fit | 0.88 | 0.35 | 0.28 |
| large | reference | 0.98 | 0.74 | 0.71 |
| gfrn_full | total | 6.81 | 6.19 | 6.12 |
| gfrn_full | preliminary_ql_fit | 0.50 | 0.28 | 0.26 |
| gfrn_full | final_ql_fit | 0.44 | 0.28 | 0.23 |
| gfrn_full | reference | 0.68 | 0.51 | 0.51 |
| nasa | total | 7.98 | 7.09 | 7.00 |
| nasa | preliminary_ql_fit | 0.74 | 0.34 | 0.30 |
| nasa | final_ql_fit | 0.64 | 0.32 | 0.28 |
| nasa | reference | 0.71 | 0.57 | 0.54 |

On these three cases the whole call is 1.10 to 1.15 times as fast with four
threads and 1.11 to 1.17 times with eight, because only the QL fits run in
parallel. Results did not depend on the thread count: all six cases passed
`compare` against the one-thread baseline with 4 and with 8 threads.

## Where the time goes

The figures below come from `Rprof(line.profiling = TRUE, gc.profiling = TRUE)`
on one profiled call of the large case (17.96 s sampled, 0.02 s interval). They
include the garbage collection triggered by each line. The profile predates the
rewrite of the gene-confidence aggregation in `make_result_tables()`, which took
about 4 s of that call and now takes less than 0.1 s. It was also taken with an
earlier edgeR release, so the edgeR times differ from the table above.

### Inside edgeR: 8.0 s (45%)

The `estimateDisp` time can only be reduced by calling edgeR differently, which
changes the method. The `glmQLFit` fits can also use several threads
(`nthreads`), which does not change the results.

| edgeR call | Called from | Seconds |
|------------|-------------|--------:|
| `estimateDisp` | `estimate_batch_dispersion()`, `R/estimate-batch-dispersion.R` | 4.44 |
| `glmQLFit`, preliminary and final | `fit_ql_model()`, `R/fit-ql.R` | 1.96 |
| `glmQLFit`, one per batch | `select_reference()`, `R/select-reference.R` | 1.36 |
| `normLibSizes` | `normalize_counts()`, `R/prepare-inputs.R` | 0.26 |

### Optimization targets in this package

Ranked by measured time.

1. **Per-gene contrast covariance**, `contrast_covariance()` in
   `R/glm-information.R`: 1.98 s (11%). An R loop over genes, run once per
   non-reference batch.
2. **Batch dispersion optimization**, `estimate_batch_dispersion()` in
   `R/estimate-batch-dispersion.R`: 1.70 s (9.5%), of which 1.68 s is inside
   `stats::dnbinom`, evaluated on the whole batch at each step of
   `stats::optim`. There is little R overhead to remove, and changing the
   number of evaluations can change the estimates.
3. **Per-gene leverage**, `effective_residual_information()` in
   `R/glm-information.R`: 1.22 s (6.8%). An R loop over genes.

`solve()` accounts for only 0.78 s across targets 1 and 3, so a faster solver
alone would gain little; the rest is the per-gene R code around it.

Count transport (`transport_counts()`, 0.60 s) is not a priority.
