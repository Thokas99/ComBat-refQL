make_result_tables <- function(prepared, selected, contrasts, transported) {
  gene_status <- make_gene_status(prepared$counts, prepared$batch, prepared$keep,
    transported$mapping_valid)
  confidence <- make_correction_confidence(contrasts, transported,
    prepared$batch, selected$reference)
  # match() keeps the first row per gene: the lowest score, ties in row order.
  ranked <- order(confidence$confidence_score)
  worst <- ranked[match(gene_status$gene, confidence$gene[ranked])]
  gene_status$confidence_score <- stats::setNames(
    confidence$confidence_score[worst], gene_status$gene)
  gene_status$confidence_label <- stats::setNames(
    confidence$confidence_label[worst], gene_status$gene)
  gene_status$noise_factor <- transported$noise_factor
  batch_quality <- make_batch_quality(prepared$batch)
  list(gene_status = gene_status, confidence = confidence,
    batch_quality = batch_quality)
}

# `compared` holds the terms that a later analysis would test.
mapping_warnings <- function(transported, compared) {
  failed <- sum(!transported$mapping_valid)
  warning_table("mapping", c(
    if (failed) as.character(cli::pluralize(
      "The adjustment failed for {failed} gene{?s}, which keep{?s/} the original counts.")),
    if (length(compared) && isTRUE(transported$overconfident > 0.1)) sprintf(
      "For %.0f%% of genes, batches have too few samples per group to carry the uncertainty of the correction. Do not test the adjusted counts; use the original counts with batch in the model.",
      100 * transported$overconfident)))
}

build_combatrefql_result <- function(prepared, model, transported, tables,
                                     timings, warnings, call) {
  design <- prepared$design
  fit <- model$fit
  dispersion <- model$dispersion
  gene_status <- tables$gene_status
  confidence <- tables$confidence
  batch_quality <- tables$batch_quality
  specification <- data.frame(
    method = "ComBat-refQL integrated reference-batch adjustment",
    normalization = "TMMwsp", mapping = "scaled counts with calibrated noise",
    reference_batch = model$reference,
    reference_selection = model$reference_selection, stringsAsFactors = FALSE)
  samples <- data.frame(
    sample = colnames(prepared$counts), batch = as.character(prepared$batch),
    group = if (is.null(prepared$group)) NA_character_ else as.character(prepared$group),
    raw_library_size = colSums(prepared$counts),
    normalization_factor = prepared$dge$samples$norm.factors,
    effective_library_size = prepared$dge$samples$lib.size *
      prepared$dge$samples$norm.factors,
    stringsAsFactors = FALSE)
  model_table <- list(
    coefficients = fit$coefficients,
    batch_dispersion = stats::setNames(dispersion$dispersion, dispersion$batch),
    prior_ql_dispersion = fit$s2.prior, posterior_ql_dispersion = fit$s2.post,
    design = data.frame(samples = nrow(design$matrix),
      coefficients = ncol(design$matrix), rank = design$rank,
      residual_df = design$residual_df,
      condition_number = design$condition_number),
    design_matrix = design$matrix)
  diagnostics <- build_diagnostics(model, transported, timings,
    prepared, design, warnings, gene_status, tables$pca, model$contrasts,
    dispersion, confidence, batch_quality)
  CombatRefQLFit(counts = transported$counts, specification = specification,
    samples = samples, gene_status = gene_status, diagnostics = diagnostics,
    call = call, model = model_table)
}
