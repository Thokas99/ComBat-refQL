# ComBat-refQL <img src="man/figures/logo.png" align="right" height="138" alt="ComBat-refQL hexagon sticker">

<!-- badges: start -->
[![R-CMD-check](https://github.com/Thokas99/ComBat-refQL/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Thokas99/ComBat-refQL/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/Thokas99/ComBat-refQL/actions/workflows/pkgdown.yaml/badge.svg)](https://thokas99.github.io/ComBat-refQL/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
<!-- badges: end -->

ComBat-refQL puts bulk RNA-seq counts from several batches on the scale of one
reference batch, while keeping the biological groups you name. You get integer
counts for the same genes and samples, ready for PCA, clustering, heatmaps or
machine learning.

<img src="man/figures/graphical-abstract.png" alt="Four plots of the counts of two genes, with samples from batch 1, batch 2 and the reference in three biological groups. In the raw counts the batches lie apart. Each batch effect is estimated with its uncertainty. Every batch then moves into the space of the reference, which stays in place. Last, the moved samples spread out a little around their group averages." width="100%">

*How the method works, drawn with made-up samples. The result is a table of counts
in the space of the reference batch, whose own counts never change.*

## Install

Needs R 4.6 or later and Bioconductor 3.24.

```r
# install.packages("pak")
Sys.setenv(R_BIOC_VERSION = "3.24") # pak may otherwise use an older Bioconductor
pak::pak("Thokas99/ComBat-refQL")
```

## Use

```r
library(combatrefql)

gfrn <- readRDS(system.file("extdata", "gfrn-vignette.rds",
  package = "combatrefql"))

fit <- combat_ref_ql(gfrn$counts, batch = gfrn$batch, group = gfrn$group)

fit@counts              # adjusted counts
summary(fit)            # what was changed
ggplot2::autoplot(fit)  # before and after, and which genes to distrust
```

Give it raw counts, with genes in rows and samples in columns. The least
dispersed batch becomes the reference, or you name one with `reference`. Its
counts are never changed.

[Get started](https://thokas99.github.io/ComBat-refQL/articles/getting-started.html)
walks through the result and shows how to run the adjustment one stage at a time.

## Before you rely on it

- **Differential expression:** prefer the original counts with batch in the
  model (edgeR, limma-voom or DESeq2). To test adjusted counts, use edgeR
  quasi-likelihood with the group you gave here. Do not test adjusted counts from
  version 0.7.0 or earlier: they report too many differences.
- **Variability:** the adjusted counts are spread a little more than the measured
  ones, to carry the uncertainty of the correction.
- **Prediction:** a fit cannot be applied to new samples. Adjusting before a
  train/test split leaks information into the test set.
- **No visible batch effect:** leave the counts alone. In simulations without
  one, adjusting added noise.
- **Confounding:** if a group exists in only one batch, the other groups must
  link the batches. A group that matches batch exactly is an error.

## How well it aligns batches

Two real datasets, before → after. Lower is better.

| Dataset | Batch R² | Mean difference | Variance difference |
|---|---:|---:|---:|
| GFRN | 0.549 → 0.031 | 1.191 → 0.081 | 0.270 → 0.178 |
| NASA GeneLab | 0.839 → 0.101 | 1.382 → 0.192 | 0.530 → 0.093 |

These measure alignment between batches, not recovery of a known biological
truth. [Validation](https://thokas99.github.io/ComBat-refQL/articles/validation.html)
defines each measure and shows how to reproduce it.

## Credits

ComBat-refQL builds on [ComBat-ref](https://doi.org/10.1016/j.csbj.2024.12.010)
([source](https://github.com/xiaoyu12/Combat-ref)) and
[ComBat-seq](https://doi.org/10.1093/nargab/lqaa078)
([source](https://github.com/zhangyuqing/ComBat-seq)), and fits its models with
edgeR. The [NASA GeneLab benchmark](https://doi.org/10.3389/fspas.2023.1200132)
supplied validation data. Run `citation("combatrefql")` to cite them.

[Report a problem](https://github.com/Thokas99/ComBat-refQL/issues) or
[contribute](https://github.com/Thokas99/ComBat-refQL/blob/main/.github/CONTRIBUTING.md).
Released under the [MIT license](LICENSE.md); the original ComBat-ref notice is in
[LICENSES](https://github.com/Thokas99/ComBat-refQL/blob/main/LICENSES/ComBat-ref-MIT.txt).
