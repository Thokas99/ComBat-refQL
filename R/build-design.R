# Share of a term that batch explains from which the package warns.
strong_overlap <- 0.8

build_design <- function(batch, group = NULL, covariates = NULL) {
  data <- data.frame(batch = batch)
  rhs <- "0 + batch"
  if (!is.null(group)) {
    data$group <- group
    rhs <- paste(rhs, "+ group")
  }
  if (!is.null(covariates)) {
    names(covariates) <- make.names(names(covariates), unique = TRUE)
    data <- cbind(data, covariates)
    rhs <- paste(rhs, "+", paste(names(covariates), collapse = " + "))
  }
  design <- stats::model.matrix(stats::as.formula(paste("~", rhs)), data)
  colnames(design)[seq_len(nlevels(batch))] <- paste0("batch", levels(batch))
  # Level "2" of `site` and a covariate `site2` give the same name.
  colnames(design) <- make.unique(colnames(design))
  assignment <- attr(design, "assign")
  decomposition <- qr(design)
  rank <- decomposition$rank
  warnings <- character()
  biology <- design[, assignment > 1L, drop = FALSE]
  # Terms that only repeat each other leave every batch contrast and fitted mean
  # unchanged, so they can go. Overlap with batch cannot be resolved.
  if (rank < ncol(design) &&
      rank == nlevels(batch) + qr(cbind(1, biology))$rank - 1L) {
    redundant <- sort(decomposition$pivot[-seq_len(rank)])
    warnings <- sprintf(
      "Dropped design columns that repeat other group or covariate terms: %s.",
      paste(colnames(design)[redundant], collapse = ", "))
    design <- design[, -redundant, drop = FALSE]
    assignment <- assignment[-redundant]
  }
  residual_df <- nrow(design) - rank
  if (rank < ncol(design) || residual_df <= 0L) {
    abort_combatrefql("combatrefql_design_error",
      "Batch is confounded with the group or covariates, or the design has no residual degrees of freedom.",
      "*" = "Remove the confounded terms, or add replicates.",
      stage = "design", rank = rank, residual_df = residual_df)
  }
  batch_matrix <- stats::model.matrix(~ 0 + batch)
  labels <- attr(stats::terms(stats::as.formula(paste("~", rhs))), "term.labels")
  biology <- which(assignment > 1L)
  entanglement <- if (!length(biology)) data.frame(
    term = character(), columns = character(), batch_association = numeric(),
    status = character(), message = character()) else do.call(rbind,
    lapply(split(biology, assignment[biology]), function(index) {
      scores <- vapply(index, function(j) {
        y <- design[, j]
        fitted <- batch_matrix %*% stats::lm.fit(batch_matrix, y)$coefficients
        denominator <- sum((y - mean(y))^2)
        if (denominator == 0) 1 else max(0, min(1, 1 - sum((y - fitted)^2) / denominator))
      }, numeric(1))
      score <- max(scores)
      term <- labels[assignment[index[1L]]]
      strong <- score >= strong_overlap
      data.frame(term = term, columns = paste(colnames(design)[index], collapse = ","),
        batch_association = score, status = if (strong) "strong" else "ordinary",
        message = if (strong) sprintf("%s is strongly associated with batch (diagnostic R2 = %.3f).", term, score) else NA_character_,
        stringsAsFactors = FALSE)
    }))
  maximum <- if (nrow(entanglement)) max(entanglement$batch_association) else 0
  if (maximum >= strong_overlap) warnings <- c(warnings,
    "The group or covariates overlap strongly with batch, so the corrections are less certain.")
  # What later analyses compare: the group, or all covariates without one.
  compared <- colnames(design)[if (is.null(group)) assignment > 1L else
    assignment == 2L]
  list(matrix = design, compared = compared, rank = rank, residual_df = residual_df,
       condition_number = kappa(design), entanglement = entanglement,
       maximum_entanglement = maximum, warnings = warning_table("design", warnings))
}
