# ComBat-refQL <img src="man/figures/logo.png" align="right" height="138" alt="ComBat-refQL hexagon sticker">

<!-- badges: start -->
[![R-CMD-check](https://github.com/Thokas99/ComBat-refQL/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Thokas99/ComBat-refQL/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/Thokas99/ComBat-refQL/actions/workflows/pkgdown.yaml/badge.svg)](https://thokas99.github.io/ComBat-refQL/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
<!-- badges: end -->

ComBat-refQL brings bulk RNA-seq counts from several batches onto the scale of one
reference batch and keeps your biological groups. You get integer counts, ready
for PCA, clustering, heatmaps or machine learning.

[Get started](https://thokas99.github.io/ComBat-refQL/articles/getting-started.html) or
[see how it compares](https://thokas99.github.io/ComBat-refQL/articles/validation.html).

<img src="man/figures/graphical-abstract.png" alt="Diagram of the method. On the left, tables of raw counts for batch 1, the reference and batch 2, each with its own pattern. Three steps follow: fit one model to all batches, shift each batch to the reference, and widen by the uncertainty of each shift. On the right, the adjusted counts of all batches share the pattern of the reference. The reference counts stay the same." width="100%">

*How the method works, drawn with made-up counts.*

## Install

Needs R 4.6 or later and Bioconductor 3.24.

```r
# install.packages("pak")
# pak may otherwise use an older Bioconductor
Sys.setenv(R_BIOC_VERSION = "3.24")
pak::pak("Thokas99/ComBat-refQL")
```

## Use

```r
library(combatrefql)

gfrn <- readRDS(system.file(
  "extdata/gfrn-vignette.rds",
  package = "combatrefql"))

fit <- combat_ref_ql(gfrn$counts,
  batch = gfrn$batch, group = gfrn$group)

# adjusted counts
fit@counts
# before and after, and which genes to check
ggplot2::autoplot(fit)
# statistics of the batches and the model
summary(fit)
```

Each run ends with what it achieved and what to do next:

```text
── Summary ──────────────────────────────────────────────── 0.4 s ──
Differences between samples explained by batch alone and by group
alone, in % of all differences before adjustment
        Before                         After
Batch   ━━━━━━━━━━━━━ 53%              ━ 2%
Group   ━ 2%                           ━ 2%

✔ Adjusted 1000 of 1000 genes to batch 3, whose counts are
unchanged

── Next ────────────────────────────────────────────────────────────
• Clustering, heatmaps, PCA or machine learning: use the adjusted
  counts, `fit@counts`
• Differential expression: use the original counts, with batch in
  the model
• Plots: `ggplot2::autoplot(fit)`
• Details: `summary(fit)`
```

Give it raw counts, with genes in rows and samples in columns. The least variable
batch becomes the reference, or you name one with `reference`. Its counts stay
exactly as measured.

[Get started](https://thokas99.github.io/ComBat-refQL/articles/getting-started.html)
explains the result and the options.

## Performance

In a benchmark on held-out data, ComBat-refQL was in line with
[ComBat-ref](https://doi.org/10.1016/j.csbj.2024.12.010) in power and speed, with far
fewer false discoveries and smaller fold-change errors.

| ComBat-refQL / ComBat-ref | Balanced | Uneven | Nearly confounded |
|:--|:-:|:-:|:-:|
| Power | 96.6% / 97.1% | 95.9% / 96.1% | 80.0% / 53.1% |
| False discovery rate | 4.3% / 25.3% | 4.7% / 34.1% | 10.9% / 69.3% |
| Fold-change error | 0.141 / 0.168 | 0.154 / 0.182 | 0.272 / 0.441 |

*Human skin from three studies. Columns show how evenly the groups were spread over the
batches. Means of 30 draws, tested with edgeR at a 5% false discovery rate.*

[Validation](https://thokas99.github.io/ComBat-refQL/articles/validation.html)
has the full results.

## Good practice

- **Differential expression:** use the original counts with batch in the model. To
  test adjusted counts, use edgeR quasi-likelihood with the same group, not
  limma-trend.
- **Prediction:** split into training and test sets before adjusting.
- **Design:** each batch should share at least one group with the others.
- **Variability:** study it in the original counts. Adjusted counts also carry the
  uncertainty of the correction.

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
