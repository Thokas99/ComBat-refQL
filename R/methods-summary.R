#' @export
S7::method(summary, CombatRefQLFit) <- function(object, ...) {
  contrast <- object@diagnostics$batch_contrasts
  shrinkage <- do.call(rbind, lapply(split(contrast, contrast$source_batch),
    function(x) data.frame(source_batch = x$source_batch[1L],
      prior_mean = x$prior_mean[1L], prior_variance = x$prior_variance[1L],
      median_weight = stats::median(x$shrinkage_weight, na.rm = TRUE),
      valid_genes = sum(x$valid), status = x$status[1L])))
  pca <- object@diagnostics$pca
  # Each share is repeated on every row of its stage.
  share <- function(column, stage) pca[[column]][match(stage, pca$stage)]
  CombatRefQLSummary(
    overview = data.frame(genes = nrow(object@counts),
      batch_share_before = share("batch_share", "Before"),
      batch_share_after = share("batch_share", "After"),
      group_share_before = share("group_share", "Before"),
      group_share_after = share("group_share", "After"),
      samples = ncol(object@counts),
      batches = length(unique(object@samples$batch)),
      groups = length(unique(stats::na.omit(object@samples$group))),
      warnings = nrow(object@diagnostics$warnings),
      low_information_batches = sum(object@diagnostics$batch_quality$status != "ok"),
      maximum_entanglement = object@diagnostics$input$maximum_entanglement),
    specification = object@specification, design = object@model$design,
    batches = object@diagnostics$batches, gene_outcomes = object@diagnostics$outcomes,
    shrinkage = shrinkage,
    dispersion = object@diagnostics$dispersion, input_actions = object@diagnostics$input_actions,
    warnings = object@diagnostics$warnings, timings = object@diagnostics$timing,
    confidence = list(genes = table(factor(object@diagnostics$correction_confidence$confidence_label,
      levels = c("high", "moderate", "low", "failed")))))
}
