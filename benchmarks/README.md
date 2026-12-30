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
cores, and `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and `RAYON_NUM_THREADS`.
`compare` warns when anything other than the commit and the modified flag differs
from the baseline.

`compare` prints seconds per stage before and after, and the speed-up (before
divided by after). `total` is the package's own timer and `wall` is the elapsed
time of the whole call. Each case is timed three times and the run with the
lowest wall time is reported. Between runs of the same code, `total` differed by
up to about 4%. Single stages often differed by 10 to 20%, and one 0.45 s stage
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
edgeR 4.10.7, limma 3.68.5, reference BLAS and LAPACK 3.12.1. Seconds:

| Stage | gfrn | small | medium | large | gfrn_full | nasa |
|-------|-----:|------:|-------:|------:|----------:|-----:|
| preparation | 0.002 | 0.002 | 0.009 | 0.016 | 0.013 | 0.013 |
| normalization | 0.008 | 0.008 | 0.070 | 0.147 | 0.102 | 0.097 |
| reference | 0.079 | 0.076 | 0.638 | 1.185 | 0.812 | 0.852 |
| preliminary_ql_fit | 0.053 | 0.065 | 0.526 | 1.026 | 0.584 | 0.730 |
| dispersion | 0.262 | 0.393 | 3.500 | 6.983 | 4.134 | 4.929 |
| final_ql_fit | 0.030 | 0.048 | 0.414 | 0.934 | 0.509 | 0.603 |
| contrast_moderation | 0.064 | 0.058 | 1.045 | 1.884 | 0.953 | 1.104 |
| mapping | 0.048 | 0.016 | 0.236 | 0.479 | 0.445 | 0.337 |
| diagnostics | 0.069 | 0.141 | 1.394 | 4.468 | 2.524 | 3.622 |
| total | 0.617 | 0.810 | 7.837 | 17.130 | 10.081 | 12.293 |
| wall | 0.619 | 0.813 | 7.844 | 17.177 | 10.094 | 12.303 |

Measured at commit `233f3d7` with a clean tree and the three thread variables
unset. Dispersion estimation is the largest stage on both full real datasets
(4.1 of 10.1 s on GFRN, 4.9 of 12.3 s on NASA GeneLab).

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
