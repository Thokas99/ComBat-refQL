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

Version 0.8.1, four cores of an Intel Xeon at 2.60 GHz, R 4.6.2, edgeR 5.0.1, limma
4.0.1. Seconds with `REFQL_NTHREADS` and `OPENBLAS_NUM_THREADS` at 1:

| Stage | gfrn | small | medium | large | gfrn_full | nasa |
|-------|-----:|------:|-------:|------:|----------:|-----:|
| preparation | 0.004 | 0.004 | 0.020 | 0.042 | 0.033 | 0.029 |
| normalization | 0.018 | 0.021 | 0.168 | 0.352 | 0.285 | 0.221 |
| reference | 0.075 | 0.086 | 0.696 | 1.325 | 0.849 | 0.813 |
| dispersion | 0.164 | 0.286 | 2.836 | 5.695 | 2.613 | 3.710 |
| final_ql_fit | 0.067 | 0.114 | 0.983 | 2.003 | 0.970 | 1.390 |
| contrast_moderation | 0.032 | 0.021 | 0.157 | 0.389 | 0.319 | 0.198 |
| mapping | 0.038 | 0.028 | 0.296 | 0.801 | 0.483 | 0.475 |
| diagnostics | 0.057 | 0.067 | 0.327 | 0.714 | 0.502 | 0.486 |
| total | 0.455 | 0.627 | 5.483 | 11.321 | 6.054 | 7.322 |
| wall | 0.469 | 0.639 | 5.529 | 11.402 | 6.118 | 7.388 |

About half of the time is `edgeR::estimateDisp()`, which fits every gene once for
each point of its dispersion grid (`estimate_gene_dispersion()`). The rest is
mostly `edgeR::glmQLFit()`: once per batch to choose the reference, and once for
the final model.

With `REFQL_NTHREADS` at 4 the whole call is 1.05 to 1.15 times as fast on the
large, gfrn_full and nasa cases, with identical results: only the QL fits run in
parallel.
