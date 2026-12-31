# combatrefql 0.7.0

## New

- **Step-by-step use.** `combat_prepare()`, `combat_fit()` and `combat_adjust()`
  run the three stages of the adjustment. Use them to inspect the model before
  adjusting, to try another reference without starting over, or to supply your
  own batch effects. `combat_ref_ql()` still does everything in one call, with
  the same arguments.
- **A confidence score that means something.** The score is now the estimated
  probability that a correction is within 1.5-fold of the true batch effect. In
  simulations and in real samples with a known effect added, it agrees with how
  often corrections are right. The old score barely separated good corrections
  from bad ones. Scores and labels therefore change for all data, and batches
  with one or two samples no longer have a fixed upper limit; their corrections
  keep the status `low_information`.
- **New diagnostic plots.** `autoplot()` now asks three questions. Did the
  batches come together (`"samples"`), with lines joining the same group across
  batches? Which corrections should you distrust (`"corrections"`), by mean
  count, size and confidence? Was the reference a sensible choice
  (`"reference"`)? The reference batch is blue in every plot.
- **New logo, graphical abstract and website design.**

## Changed results

- Weak batch effects are corrected more cautiously, without any setting. When a
  batch differs little from the reference, only genes that stand out from the
  others keep their own correction. In simulations without a batch effect this
  cuts the added error by more than half. Datasets with strong batch effects
  barely change: the validation measures move by at most 0.7%. Genes with a large
  effect in an otherwise weak batch are corrected less fully than before.

## Bug fixes

- Covariates without row names are now an error, as documented. Before, samples
  named `"1"`, `"2"`, ... in another order could be matched to the wrong rows
  without any message.
- A batch name with braces no longer stops a run with `verbose = TRUE`.
- Design warnings are no longer given twice.
- `chunk_size = Inf` and very large values give a clear error.
- Unused `group` and `batch` levels are recorded by name in
  `@diagnostics$input$unused_factor_levels`, which is now empty when there are
  none.
- Gene and batch names with spaces can no longer be mixed up in the confidence
  table.

## Breaking changes

- `autoplot()` no longer has the types `"confidence"`, `"shrinkage"` and
  `"outcomes"`. Use `"corrections"`.
- Result fields that repeated others are gone:

  | Removed | Use instead |
  |:--|:--|
  | `@model$nb_dispersion` | `@model$reference_dispersion` |
  | `@model$ql_dispersion` | `@model$prior_ql_dispersion` (renamed) |
  | `@gene_status$adjusted`, `fit_valid`, `mapping_valid` | `@gene_status$status` |
  | `@diagnostics$ql`, `summary(fit)@ql` | dispersions in `@model`; the rest were constants or ranges of them, except the average QL dispersion, which is no longer stored |
  | `@diagnostics$dispersion$baseline_dispersion` | `reference_dispersion` in the same table |
  | `@diagnostics$dispersion$precision_formula` | none; it was a constant |
  | `@diagnostics$batch_contrasts$converged` | `status` in the same table |
  | `@diagnostics$batches$effective_residual_information` | `residual_df` in the same table |
  | `@diagnostics$batch_quality$confidence`, `reference_eligible`, `selected_reference` | `status` in the same table, and `@diagnostics$batches` |
  | `@diagnostics$input` columns `design_rank`, `coefficients`, `residual_df`, `condition_number` | `@model$design` |
  | `@specification$zero_handling` | none; it was a constant |

## Documentation

- Simplified the README and articles, and redesigned the website.

# combatrefql 0.0.6

- `combat_ref_ql()` has a new last argument, `nthreads` (default 1), for the
  edgeR quasi-likelihood fits. Results do not depend on it, and the other stages
  run serially.
- The minimum R version is now 4.6 and the minimum edgeR version is now 5.0.0,
  which Bioconductor 3.24 provides.
- `combat_ref_ql()` is faster, about 1.6 to 1.9 times on the benchmarks and on
  the full validation data. Adjusted counts are almost unchanged: at most 0.06%
  differ on the validation data.
- Fixed a covariate named `batch` or `group` being silently ignored. Such names,
  and duplicated names, are now input errors.
- Numeric covariates are centred and scaled, so large or small units (such as
  dates or read numbers) no longer fail, and the unit does not change the result
  beyond rounding noise.
- Group or covariate terms that repeat each other are dropped with a warning.
  Confounding with batch is still an error.
- A sample that is all zero after rounding and infinite covariate values are
  now clear input errors.
- Fixed large counts being mapped to smaller values because their tail
  probability could not be represented. Counts too extreme even for that (tail
  probability below `exp(-300)`) are now scaled and counted in `tail_events`.
- The `batch_dispersion` status `not_converged` is now `at_search_limit`, and
  its always-empty `iterations` column is gone. The `complete_pooling` shrinkage
  status is now `zero_prior_variance`.

# combatrefql 0.0.5

- Fixed `combat_ref_ql()` failing with edgeR 5, where `glmQLFit()` no longer
  accepts `prior.count`. On the full validation datasets a small share of
  adjusted counts differs between edgeR 4 and 5.
- The minimum edgeR version is now 4.4. The previous minimum, 4.2, does not
  work.
- Building the diagnostics no longer slows quadratically with the number of
  genes. Full fits on the validation datasets take about a quarter less time.
- `fit@diagnostics$timing` has a new `diagnostics` stage, and `total` now
  includes it.
- Documented how sample metadata is aligned: `covariates` needs row names equal
  to `colnames(counts)`.
- Fixed the mid-P equation in the method article and corrected several
  statements in the README and articles. The getting-started article now runs on
  the bundled GFRN subset.

# combatrefql 0.0.4

- Added a ggplot2-compatible `autoplot()` interface with a default 2 × 2
  diagnostic overview and individual reference, confidence, moderation, and
  outcome plots.
- Added `ggplot2` and `patchwork` as runtime plotting dependencies.
- Simplified the package startup message and refreshed the README and package
  reference documentation.
- Added a dedicated diagnostic-plots vignette showing the four `autoplot()`
  diagnostics individually and as the default 2 × 2 overview, with pkgdown
  website integration.
- Updated the plotting vignette to use a compact bundled subset of the real
  GFRN benchmark, with pinned-source provenance and no build-time download.

# combatrefql 0.0.3

## User interface

- Simplified the `combat_ref_ql()` interface and moved fixed implementation
  choices behind the public API.
- Replaced multi-level verbosity with logical `verbose`.
- Streamlined console reporting with `cli`, including concise progress,
  outcomes, and total runtime.

## Diagnostics

- Refined fit and summary presentation around reference selection, gene
  outcomes, correction confidence, and interpretable batch diagnostics.
- Retained detailed diagnostics and timing information inside fitted objects
  for reproducibility and inspection.

## Documentation

- Expanded downstream-analysis guidance.
- Redesigned the README and pkgdown website.
- Refreshed examples, vignettes, documentation, and release metadata.

# combatrefql 0.0.2

- Added structured input, design-entanglement, batch-quality, per-correction,
  and conservative per-gene confidence diagnostics without changing the fitted
  statistical formulation or count transport.
- Singleton source batches now use the existing shared-information fallback,
  are excluded from automatic reference selection, and are labelled
  low-confidence; two-sample batches are labelled limited-information.
- Added explicit warnings for strong batch/biology association and rank-based
  errors for exact aliasing or non-identifiable designs.
- Added first-class integration coverage for calls without groups or covariates.
- Added the input-sanity and correction-confidence vignette, concise confidence
  summaries, and pkgdown navigation for all guides.

# combatrefql 0.0.1

- Initial public implementation of ComBat-refQL.
- QL-based reference-batch modelling with evidence-adaptive EB moderation.
- Hierarchical batch-specific negative-binomial dispersion.
- Deterministic mid-P count transport with exact reference preservation.
- Validated S7 fit and summary objects with typed conditions and tidy diagnostic
  tables.
- Audited fractional-count rounding, deterministic chunked transport, and
  biologically adjusted automatic reference scoring.
- Reproducible real-data validation on GFRN and NASA GeneLab.
- Added the getting-started, method, and validation vignettes, package website,
  README installation guidance, citation metadata, and GitHub Pages deployment.
