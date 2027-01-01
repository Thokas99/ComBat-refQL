All notable changes to this project are documented here. The format is based on
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## combatrefql [0.8.0] (2027-01-01)

An updated version of the method. In a benchmark on data not used to develop it,
performance was in line with ComBat-ref: comparable power, similar or lower
fold-change errors, and a false discovery rate closer to the nominal 5% when tested
with edgeR.

### Added

- A benchmark against ComBat-ref, ComBat-seq, DESeq2-MultiBatch, limma and RUV-III
  on data with known differences. The validation article reports it, including the
  comparisons that favour other methods.
- `fit@gene_status$noise_factor` and `combat_fit()$uncertainty` show how much
  uncertainty about the batch effect each gene carries.

### Changed

- **Adjusted counts change for all data.** All batch effects of a gene are now
  estimated together and removed by rescaling its counts. Before, counts were
  mapped to the distribution of the reference batch, which also gave them its
  low variation.
- The adjusted counts carry the uncertainty about the batch effect as extra
  spread, matched to the group or covariates you supply. Testing them without
  batch in the model is now close to testing with it. A warning appears when
  batches are too small to carry that uncertainty.
- Batches align less closely than in version 0.7.0, because the other batches no
  longer take on the low variation of the reference and carry extra spread. The
  batch R² after adjustment is 0.110 instead of 0.031 on GFRN and 0.246 instead of
  0.101 on NASA GeneLab.
- The confidence score uses the uncertainty of the shrunken batch effect.
- `fit@specification$mapping` replaces `transport`, and the column
  `posterior_se` in `fit@diagnostics$batch_contrasts` replaces `adaptive_weight`
  and `standard_eb_delta`.
- Rounding keeps the total of each group within a batch, so that genes nearly
  silent in the reference keep their group differences.
- The README opens with a new diagram of the method.
- The changelog follows Keep a Changelog 1.1.0.

### Removed

- The argument `chunk_size` of `combat_ref_ql()` and `combat_adjust()`. It no
  longer has a purpose.
- The mapping diagnostics `tail_events`, `reference_invariant`, `seconds` and the
  dispersion ranges.

### Fixed

- Testing adjusted counts for group differences gave far too many false
  positives, above all when batch and group overlap. Results from the adjusted
  counts of version 0.7.0 and earlier should be checked with the original counts
  and batch in the model.
- Genes that are nearly silent in the reference batch no longer lose their counts
  in the other batches.
- The validation article named NASA studies that are not in the data. The 35
  samples come from GLDS-48, GLDS-137 and GLDS-242.

## combatrefql [0.7.0] (2026-12-31)

### Added

- `combat_prepare()`, `combat_fit()` and `combat_adjust()` run the adjustment one
  stage at a time. Use them to inspect the model before adjusting, to try another
  reference without starting over, or to supply your own batch effects.
  `combat_ref_ql()` still does everything in one call, with the same arguments.
- `autoplot(type = "samples")` shows the samples before and after adjustment,
  with lines joining the same group across batches.
- `autoplot(type = "corrections")` shows the size and confidence of each
  correction, and names the largest doubtful ones.
- Package logo and graphical abstract.

### Changed

- Weak batch effects are corrected more cautiously, without any setting. When a
  batch differs little from the reference, only genes that stand out from the
  others keep their own correction. In simulations without a batch effect this
  cuts the added error by more than half. Datasets with strong batch effects
  barely change: the validation measures move by at most 0.7%. Genes with a large
  effect in an otherwise weak batch are corrected less fully than before.
- The confidence score is now the estimated probability that a correction is
  within 1.5-fold of the true batch effect. In simulations and in real samples
  with a known effect added, it agrees with how often corrections are right.
  Scores and labels change for all data.
- Batches with one or two samples no longer have a fixed upper limit on their
  confidence. Their corrections keep the status `low_information`.
- `autoplot(type = "reference")` sorts the batches by their variation, and the
  default overview stacks the three plots.
- `@model$ql_dispersion` is renamed to `@model$prior_ql_dispersion`.
- ggplot2 3.5.0 or later is required.
- The README, articles and website are shorter and redesigned.

### Removed

- The `autoplot()` types `"confidence"`, `"shrinkage"` and `"outcomes"`. Use
  `"corrections"`.
- Result fields that repeated others:

  | Removed | Use instead |
  |:--|:--|
  | `@model$nb_dispersion` | `@model$reference_dispersion` |
  | `@gene_status$adjusted`, `fit_valid`, `mapping_valid` | `@gene_status$status` |
  | `@diagnostics$ql`, `summary(fit)@ql` | dispersions in `@model`; the rest were constants or ranges of them, except the average QL dispersion, which is no longer stored |
  | `@diagnostics$dispersion$baseline_dispersion` | `reference_dispersion` in the same table |
  | `@diagnostics$dispersion$precision_formula` | none; it was a constant |
  | `@diagnostics$batch_contrasts$converged` | `status` in the same table |
  | `@diagnostics$batches$effective_residual_information` | `residual_df` in the same table |
  | `@diagnostics$batch_quality$confidence`, `reference_eligible`, `selected_reference` | `status` in the same table, and `@diagnostics$batches` |
  | `@diagnostics$input` columns `design_rank`, `coefficients`, `residual_df`, `condition_number` | `@model$design` |
  | `@specification$zero_handling` | none; it was a constant |

### Fixed

- Covariates without row names are now an error, as documented. Before, samples
  named `"1"`, `"2"`, ... in another order could be matched to the wrong rows
  without any message.
- A batch name with braces no longer stops a run with `verbose = TRUE`.
- Design warnings are no longer given twice.
- `chunk_size = Inf` and very large values give a clear error.
- Unused `group` and `batch` levels are recorded by name in
  `@diagnostics$input$unused_factor_levels`, which is empty when there are none.
- Gene and batch names with spaces can no longer be mixed up in the confidence
  table.

## combatrefql [0.0.6] (2026-12-31)

### Added

- `combat_ref_ql()` has a new last argument, `nthreads` (default 1), for the
  edgeR quasi-likelihood fits. Results do not depend on it, and the other stages
  run serially.

### Changed

- R 4.6 and edgeR 5.0.0 or later are required. Bioconductor 3.24 provides this
  edgeR version.
- `combat_ref_ql()` is about 1.6 to 1.9 times faster on the benchmarks and on the
  full validation data. At most 0.06% of the adjusted counts differ on the
  validation data.
- Numeric covariates are centred and scaled, so large or small units (such as
  dates or read numbers) no longer fail, and the unit does not change the result
  beyond rounding noise.
- Group or covariate terms that repeat each other are dropped with a warning.
  Confounding with batch is still an error.
- The `batch_dispersion` status `not_converged` is now `at_search_limit`, and the
  `complete_pooling` shrinkage status is now `zero_prior_variance`.

### Removed

- The always-empty `iterations` column of `batch_dispersion`.

### Fixed

- A covariate named `batch` or `group` was silently ignored. Such names, and
  duplicated names, are now input errors.
- A sample that is all zero after rounding and infinite covariate values are now
  clear input errors.
- Large counts are no longer mapped to smaller values when their tail probability
  cannot be represented. Counts too extreme even for that (tail probability below
  `exp(-300)`) are scaled and counted in `tail_events`.

## combatrefql [0.0.5] (2026-12-30)

### Added

- `fit@diagnostics$timing` has a `diagnostics` stage, which `total` includes.
- Documentation of how sample metadata is aligned: `covariates` needs row names
  equal to `colnames(counts)`.

### Changed

- edgeR 4.4 or later is required. The previous minimum, 4.2, does not work.
- Building the diagnostics no longer slows quadratically with the number of
  genes. Full fits on the validation datasets take about a quarter less time.
- The getting-started article runs on the bundled GFRN subset.

### Fixed

- `combat_ref_ql()` failed with edgeR 5, where `glmQLFit()` no longer accepts
  `prior.count`. On the full validation datasets a small share of adjusted counts
  differs between edgeR 4 and 5.
- The mid-P equation in the method article, and several statements in the README
  and articles.

## combatrefql [0.0.4] (2026-08-25)

### Added

- `autoplot()` for fitted objects, with a 2 × 2 diagnostic overview and separate
  reference, confidence, moderation and outcome plots. It needs `ggplot2` and
  `patchwork`.
- An article on the diagnostic plots, using a bundled subset of the GFRN data.

### Changed

- The startup message is shorter, and the README and reference pages are
  refreshed.

## combatrefql [0.0.3] (2026-08-07)

### Added

- Guidance on downstream analysis.

### Changed

- `combat_ref_ql()` has a simpler interface. Fixed implementation choices are no
  longer arguments.
- `verbose` is `TRUE` or `FALSE` instead of several levels.
- Console messages are shorter and show progress, outcomes and total run time.
- Printed fits and summaries focus on the reference, gene outcomes, confidence
  and batch diagnostics. Detailed diagnostics and timings stay in the fit.
- The README and website are redesigned.

## combatrefql [0.0.2] (2026-08-06)

### Added

- Diagnostics for the input, the association between batch and biology, the
  quality of each batch, and the confidence of each correction and gene. Adjusted
  counts do not change.
- Warnings for a strong association between batch and biology, and errors for
  designs that cannot be estimated.
- An article on input checks and confidence.

### Changed

- Batches with one sample use the shared-information fallback, are never chosen
  as the reference automatically, and are labelled low confidence. Batches with
  two samples are labelled limited information.

## combatrefql [0.0.1] (2026-08-05)

### Added

- First public version of ComBat-refQL: quasi-likelihood modelling against a
  reference batch, with empirical Bayes moderation of the batch effects.
- Negative-binomial dispersion for each batch.
- Deterministic mid-P mapping of counts that never changes the reference batch.
- Automatic choice of the reference, adjusted for biology.
- S7 fit and summary objects with diagnostic tables.
- Validation on the GFRN and NASA GeneLab data.
- Getting-started, method and validation articles, and the package website.

[Unreleased]: https://github.com/Thokas99/ComBat-refQL/compare/v0.8.0...HEAD
[0.8.0]: https://github.com/Thokas99/ComBat-refQL/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/Thokas99/ComBat-refQL/compare/v0.0.6...v0.7.0
[0.0.6]: https://github.com/Thokas99/ComBat-refQL/compare/v0.0.5...v0.0.6
[0.0.5]: https://github.com/Thokas99/ComBat-refQL/compare/v0.0.4...v0.0.5
[0.0.4]: https://github.com/Thokas99/ComBat-refQL/compare/v0.0.3...v0.0.4
[0.0.3]: https://github.com/Thokas99/ComBat-refQL/compare/v0.0.2...v0.0.3
[0.0.2]: https://github.com/Thokas99/ComBat-refQL/compare/24de320...v0.0.2
[0.0.1]: https://github.com/Thokas99/ComBat-refQL/tree/24de320
