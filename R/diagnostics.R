make_gene_status <- function(counts, batch, keep, mapping_valid) {
  zero_support <- vapply(levels(batch), function(x) rowSums(counts[, batch == x, drop = FALSE]) == 0, logical(nrow(counts)))
  if (is.null(dim(zero_support))) zero_support <- matrix(zero_support, ncol = 1L)
  zero_labels <- stats::setNames(character(nrow(counts)), rownames(counts))
  for (j in seq_len(nlevels(batch))) {
    zero <- zero_support[, j]
    zero_labels[zero] <- paste0(zero_labels[zero],
      ifelse(nzchar(zero_labels[zero]), ",", ""), levels(batch)[j])
  }
  status <- rep("unsupported", nrow(counts))
  status[keep] <- ifelse(mapping_valid, "adjusted", "failed")
  reason <- rep("all zero in at least one batch", nrow(counts))
  reason[status == "adjusted"] <- NA_character_
  reason[status == "failed"] <- "adjustment failed; original row retained"
  data.frame(gene = rownames(counts), status = status, reason = reason,
    zero_batches = zero_labels,
    stringsAsFactors = FALSE)
}

confidence_label <- function(score, mapping_valid = TRUE) {
  mapping_valid <- rep_len(mapping_valid, length(score))
  ifelse(!mapping_valid, "failed",
    ifelse(score >= 0.75, "high", ifelse(score >= 0.5, "moderate", "low")))
}

# Probability that a correction is within 1.5-fold of the true batch effect.
confidence_score <- function(contrasts)
  2 * stats::pnorm(log(1.5) / contrasts$posterior_se) - 1

make_correction_confidence <- function(contrast, transported, batch, reference) {
  key <- function(gene, source) paste(gene, source, sep = "\r")
  mapping_valid <- contrast$valid & !key(contrast$gene, contrast$source_batch) %in%
    key(transported$failures$gene, transported$failures$source_batch)
  samples <- as.integer(table(batch)[contrast$source_batch])
  score <- ifelse(mapping_valid, confidence_score(contrast), 0)
  data.frame(gene = contrast$gene, source_batch = contrast$source_batch,
    reference_batch = reference, confidence_score = score,
    confidence_label = confidence_label(score, mapping_valid),
    ql_se = contrast$ql_se, shrinkage_weight = contrast$shrinkage_weight,
    posterior_se = contrast$posterior_se, mapping_valid = mapping_valid,
    status = ifelse(!mapping_valid, "failed",
      ifelse(samples <= 2L, "low_information", "ok")),
    reason = ifelse(!mapping_valid, "mapping failed",
      ifelse(samples == 1L, "singleton source batch",
        ifelse(samples == 2L, "two-sample source batch", NA_character_))),
    stringsAsFactors = FALSE)
}

make_batch_quality <- function(batch) {
  samples <- as.integer(table(batch))
  size <- pmin(samples, 3L)
  data.frame(batch = levels(batch), samples = samples,
    status = c("low_confidence", "limited_information", "ok")[size],
    message = c("Singleton: its dispersion is borrowed from the other batches.",
      "Two samples provide limited independent information.",
      "No batch-level limitation detected.")[size], stringsAsFactors = FALSE)
}

make_outcomes <- function(gene_status) {
  levels <- c("adjusted", "unsupported", "failed")
  genes <- tabulate(match(gene_status$status, levels), nbins = length(levels))
  data.frame(outcome = levels, genes = genes,
    proportion = genes / nrow(gene_status), stringsAsFactors = FALSE)
}

build_diagnostics <- function(selected, transported, timings, prepared, design,
                              warnings, gene_status, pca, contrasts, dispersion,
                              confidence, batch_quality) {
  list(
    batches = selected$batches,
    mapping = transported$mapping,
    mapping_failures = transported$failures,
    timing = timings,
    input = cbind(prepared$input,
      maximum_entanglement = design$maximum_entanglement,
      entanglement_warning = design$maximum_entanglement >= 0.8),
    design_entanglement = design$entanglement,
    batch_quality = batch_quality,
    correction_confidence = confidence,
    input_actions = prepared$input_actions,
    warnings = warnings,
    outcomes = make_outcomes(gene_status),
    pca = pca,
    batch_contrasts = contrasts,
    dispersion = dispersion
  )
}
