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

<img src="man/figures/graphical-abstract.png" alt="Diagram of the method. On the left, tables of raw counts for batch 1, the reference and batch 2, each with its own pattern. Three steps follow: fit one model to all batches, shift each batch to the reference, and widen by the uncertainty of each shift. On the right, the adjusted counts of all batches share the pattern of the reference. The reference counts stay the same." width="100%">

*How the method works, drawn with made-up counts.*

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
- **Variability:** the adjusted counts are spread more than the measured ones, to
  carry the uncertainty of the correction. Do not use them to study variability.
- **Prediction:** a fit cannot be applied to new samples. Adjusting before a
  train/test split leaks information into the test set.
- **No visible batch effect:** leave the counts alone. In simulations without
  one, adjusting added noise.
- **Confounding:** if a group exists in only one batch, the other groups must
  link the batches. A group that matches batch exactly is an error.

## Performance

Version 0.8.0 is an updated version of ComBat-refQL. On benchmark data that had
not been used to develop it, its performance was in line with
[ComBat-ref](https://doi.org/10.1016/j.csbj.2024.12.010): power was comparable
and fold-change errors were similar or lower. Its false discovery rate was closer
to the nominal 5%.

| Measure | Batch and group | ComBat-refQL | ComBat-ref |
|:--|:--|--:|--:|
| Power | balanced | 79.1% | 79.5% |
| | uneven | 78.4% | 78.3% |
| | nearly confounded | 41.6% | 38.6% |
| False discovery rate | balanced | 5.7% | 30.3% |
| | uneven | 4.6% | 33.9% |
| | nearly confounded | 13.5% | 68.2% |
| Fold-change error, NASA GeneLab | balanced | 0.322 | 0.381 |
| | uneven | 0.326 | 0.395 |
| | nearly confounded | 0.503 | 0.567 |
| Fold-change error, SEQC | balanced | 0.109 | 0.108 |
| | uneven | 0.114 | 0.117 |
| | nearly confounded | 0.132 | 0.205 |

*Means of 30 draws per row. Fold-change error is the root mean squared error on the
log2 scale. Adjusted counts were tested with edgeR quasi-likelihood without batch in
the model. Power and false discovery rate come from differences planted in NASA
GeneLab samples.*

- When batch and group are nearly confounded, the false discovery rate stays above
  5%.
- With limma-trend, ComBat-ref had the lower fold-change error on the NASA data.
- ComBat-ref brings batches closer together and runs faster. If you need the
  tightest clusters, compare both.

[Validation](https://thokas99.github.io/ComBat-refQL/articles/validation.html)
gives the intervals, the other methods, the alignment of two real datasets and the
steps to reproduce them.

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
