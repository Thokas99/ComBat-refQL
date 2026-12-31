# ComBat-refQL

[![R-CMD-check](https://github.com/Thokas99/ComBat-refQL/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Thokas99/ComBat-refQL/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/Thokas99/ComBat-refQL/actions/workflows/pkgdown.yaml/badge.svg)](https://thokas99.github.io/ComBat-refQL/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)

**Reference-batch adjustment for bulk RNA-seq counts.**

ComBat-refQL fits batch effects with edgeR quasi-likelihood models, moderates
them with empirical Bayes, and maps the counts of the other batches toward one
observed reference batch, keeping the biological groups and covariates in the
model. It returns integer counts for the same genes and samples. Use it when
PCA, clustering, heatmaps or machine learning need samples from several batches
on one scale.

[Documentation](https://thokas99.github.io/ComBat-refQL/) ·
[Latest release](https://github.com/Thokas99/ComBat-refQL/releases/latest)

## Installation

```r
# install.packages("pak")
Sys.setenv(R_BIOC_VERSION = "3.24") # pak may otherwise use an older Bioconductor
pak::pak("Thokas99/ComBat-refQL")
```

ComBat-refQL requires R 4.6 or later with Bioconductor 3.24 (edgeR 5.0 or
later).

## Quick start

The package bundles 1,000 genes of the GFRN dataset (47 samples, 3 batches).

```r
library(combatrefql)

gfrn <- readRDS(system.file("extdata", "gfrn-vignette.rds",
  package = "combatrefql"))

fit <- combat_ref_ql(gfrn$counts, batch = gfrn$batch, group = gfrn$group)

fit
summary(fit)
adjusted_counts <- fit@counts
head(fit@gene_status)
```

## Inputs

- `counts`: raw counts, genes in rows and samples in columns, with unique row
  and column names. Fractional values are rounded and the rounding is recorded
  in the fit; `fractional_counts = "error"` rejects them instead.
- `batch`: one label per sample, at least two batches.
- `group` (optional): the biological group to keep.
- `covariates` (optional): a data frame or matrix with one row per sample and
  **row names equal to `colnames(counts)`**.
- `reference` (optional): the name of the target batch.

A named `batch` or `group` vector is reordered to match the columns of `counts`;
an unnamed one must already follow column order. Covariate rows are reordered by
row name. A group or covariate that is exactly confounded with batch is an
error; terms that only repeat each other are dropped with a warning.

## Choosing downstream data

> **Differential expression:** use the original counts and include batch in the
> statistical model (edgeR, limma-voom, DESeq2 or similar).

Use adjusted counts for analyses of the expression matrix itself, such as PCA,
clustering and integrative analysis. `combat_ref_ql()` cannot apply a fit to new
samples: it uses every sample and group label you give it, so adjusting before a
train/test split leaks information into the test set.

## Diagnostics

The fit records input changes, reference scores, batch quality, correction
confidence, gene outcomes and stage timings. Genes that are all zero in any
batch, and genes whose mapping fails, keep their original counts;
`fit@gene_status` lists them. `ggplot2::autoplot(fit)` plots the main
diagnostics. See
[Input sanity and correction confidence](https://thokas99.github.io/ComBat-refQL/articles/input-sanity-and-confidence.html).

![PCA of the bundled GFRN subset before and after adjustment](man/figures/README-before-after.png)

The bundled subset in logCPM, before and after adjustment (axis scales differ).
Raw samples cluster by batch. After adjustment the GFP controls of the three
batches overlap, HER2 and wild-type KRAS samples stand apart, and EGFR samples
stay close to the controls. This illustrates the output on a subset; it is not a
validation result.

## Reference selection

Set `reference` when one batch is the scientific target. Otherwise the package
fits each batch with at least two samples on its own, adjusting for the groups
and covariates that can be estimated within it, and picks the batch with the
smallest edgeR negative-binomial dispersion. Counts of the reference batch are
returned unchanged.

## Method and validation

The [method article](https://thokas99.github.io/ComBat-refQL/articles/method.html)
describes the model, the moderation and the count mapping. The validation suite
measures cross-batch alignment on two real datasets (raw → adjusted; smaller is
better):

| Dataset | Conditional batch R² | Mean-alignment RMSE | Residual variance alignment |
|---|---:|---:|---:|
| GFRN | 0.54941 → 0.03102 | 1.19145 → 0.08133 | 0.27014 → 0.17786 |
| NASA GeneLab | 0.83903 → 0.10078 | 1.38250 → 0.19177 | 0.53028 → 0.09293 |

These measure alignment, not recovery of a known biological truth. See the
[validation article](https://thokas99.github.io/ComBat-refQL/articles/validation.html).

## Repository layout

`R/`, `tests/` and `vignettes/` hold the package, its tests and articles;
`validation/` the real-data validation; `benchmarks/` timing and parity checks;
`data-raw/` the scripts for the bundled data and the figure. See the
[contributing guide](https://github.com/Thokas99/ComBat-refQL/blob/main/.github/CONTRIBUTING.md)
and report problems in a
[GitHub issue](https://github.com/Thokas99/ComBat-refQL/issues).

## Citation

ComBat-refQL builds on these methods and validation resources:

- **ComBat-ref**: Xiaoyu Zhang, *Highly effective batch effect correction
  method for RNA-seq count data*:
  [article](https://doi.org/10.1016/j.csbj.2024.12.010) ·
  [source repository](https://github.com/xiaoyu12/Combat-ref)
- **ComBat-seq**: Yuqing Zhang, Giovanni Parmigiani and W. Evan Johnson,
  *ComBat-seq: batch effect adjustment for RNA-seq count data*:
  [article](https://doi.org/10.1093/nargab/lqaa078) ·
  [source repository](https://github.com/zhangyuqing/ComBat-seq)
- **NASA GeneLab benchmark**: Sanders et al., *Batch effect correction methods
  for NASA GeneLab transcriptomic datasets*:
  [article](https://doi.org/10.3389/fspas.2023.1200132)

Run `citation("combatrefql")` and `citation("edgeR")` for the full entries.

## License

[MIT](LICENSE.md). The original ComBat-ref MIT notice is kept in
[LICENSES/ComBat-ref-MIT.txt](https://github.com/Thokas99/ComBat-refQL/blob/main/LICENSES/ComBat-ref-MIT.txt).
