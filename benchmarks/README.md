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
edgeR 4.10.7, limma 3.68.5, reference BLAS and LAPACK 3.12.1. Seconds:

| Stage | gfrn | small | medium | large | gfrn_full | nasa |
|-------|-----:|------:|-------:|------:|----------:|-----:|
| preparation | 0.002 | 0.002 | 0.008 | 0.015 | 0.011 | 0.012 |
| normalization | 0.008 | 0.008 | 0.152 | 0.139 | 0.097 | 0.084 |
| reference | 0.078 | 0.073 | 0.717 | 1.164 | 0.794 | 0.830 |
| preliminary_ql_fit | 0.052 | 0.074 | 0.623 | 1.230 | 0.578 | 0.863 |
| dispersion | 0.260 | 0.398 | 3.450 | 6.883 | 4.038 | 4.799 |
| final_ql_fit | 0.031 | 0.054 | 0.524 | 1.041 | 0.518 | 0.758 |
| contrast_moderation | 0.065 | 0.060 | 0.941 | 2.006 | 0.947 | 1.076 |
| mapping | 0.048 | 0.016 | 0.244 | 0.466 | 0.438 | 0.331 |
| diagnostics | 0.006 | 0.009 | 0.073 | 0.108 | 0.068 | 0.080 |
| total | 0.552 | 0.697 | 6.736 | 13.061 | 7.492 | 8.843 |
| wall | 0.554 | 0.699 | 6.743 | 13.074 | 7.505 | 8.852 |

Measured at commit `28253e3` with a clean tree and the three thread variables
unset. Dispersion estimation is the largest stage on both full real datasets
(4.0 of 7.5 s on GFRN, 4.8 of 8.8 s on NASA GeneLab).

## Where the time goes

The figures below come from `Rprof(line.profiling = TRUE, gc.profiling = TRUE)`
on one profiled call of the large case (17.96 s sampled, 0.02 s interval). They
include the garbage collection triggered by each line. The profile predates the
rewrite of the gene-confidence aggregation in `make_result_tables()`, which took
about 4 s of that call and now takes less than 0.1 s. It also predates dropping
`prior.count = 0` from `glmQLFit()`, which edgeR 5 rejects; on edgeR 4 the two
QL fits now also compute shrunk coefficients that the package does not use.

### Inside edgeR: 8.0 s (45%)

These times can only be reduced by calling edgeR differently, which changes the
method.

| edgeR call | Called from | Seconds |
|------------|-------------|--------:|
| `estimateDisp` | `estimate_batch_dispersion()`, `R/estimate-batch-dispersion.R` | 4.44 |
| `glmQLFit`, preliminary and final | `fit_ql_model()`, `R/fit-ql.R` | 1.96 |
| `glmQLFit`, one per batch | `select_reference()`, `R/select-reference.R` | 1.36 |
| `normLibSizes` | `normalize_counts()`, `R/prepare-inputs.R` | 0.26 |

edgeR 5 can run `glmQLFit` on several threads through its `nthreads` argument.
On 20,000 genes x 48 samples with edgeR 5.0.1, one fit took 0.73 s on one
thread, 0.30 s on four and 0.25 s on eight. The package does not pass
`nthreads` yet, and `options(edgeR.nthreads = )` had no effect on `glmQLFit` or
`estimateDisp` in that test.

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
