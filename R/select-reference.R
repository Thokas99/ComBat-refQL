reference_table_columns <- c("batch", "samples", "reference_score", "selected",
  "selection_method", "local_formula", "local_columns", "dropped_columns",
  "missing_levels", "unexplained_biology", "fallback", "fallback_reason",
  "residual_df",
  "reference_eligible", "second_best", "score_margin")

build_local_reference_design <- function(n, group = NULL, covariates = NULL) {
  data <- data.frame(row.names = seq_len(n))
  candidates <- character()
  dropped <- character()
  missing <- character()

  add_candidate <- function(name, value) {
    if (is.character(value)) value <- factor(value)
    if (is.factor(value)) {
      absent <- setdiff(levels(value), unique(as.character(value)))
      if (length(absent)) missing <<- c(missing, paste0(name, ":", absent))
      value <- droplevels(value)
    }
    if (length(unique(value)) < 2L) {
      dropped <<- c(dropped, name)
      return()
    }
    data[[name]] <<- value
    candidates <<- c(candidates, name)
  }

  if (!is.null(group)) add_candidate("group", group)
  if (!is.null(covariates)) {
    names(covariates) <- make.names(names(covariates), unique = TRUE)
    for (name in names(covariates)) add_candidate(name, covariates[[name]])
  }

  accepted <- character()
  # A term that differs between these samples but cannot be estimated from them stays
  # in the noise. One that repeats the accepted terms does not.
  unexplained <- FALSE
  design <- matrix(1, n, 1L, dimnames = list(NULL, "(Intercept)"))
  for (term in candidates) {
    proposed <- stats::model.matrix(stats::reformulate(c(accepted, term)), data)
    rank <- qr(proposed)$rank
    if (rank < ncol(proposed) || n - rank <= 0L) {
      dropped <- c(dropped, term)
      unexplained <- unexplained || rank > ncol(design)
    } else {
      accepted <- c(accepted, term)
      design <- proposed
    }
  }

  fallback <- !length(accepted)
  list(
    matrix = design,
    formula = if (length(accepted))
      paste("~ 1 +", paste(accepted, collapse = " + ")) else "~ 1",
    dropped_columns = paste(dropped, collapse = ","),
    missing_levels = paste(missing, collapse = ","),
    unexplained_biology = unexplained,
    fallback = fallback,
    fallback_reason = if (fallback) {
      if (length(dropped)) "no biological term was locally estimable" else "no biological terms supplied"
    } else NA_character_,
    residual_df = n - qr(design)$rank
  )
}

# The common NB dispersion that edgeR::glmQLFit() estimates from the most
# abundant genes, without the fit around it. The rule is in ?glmQLFit.
common_dispersion <- function(dge, design, nthreads) {
  genes <- nrow(dge)
  share <- limma::chooseLowessSpan(genes * sqrt(nrow(design) - ncol(design)),
    small.n = 20, min.span = 0.02)
  top <- order(edgeR::aveLogCPM(dge),
    decreasing = TRUE)[seq_len(min(ceiling(share * genes), 10000))]
  edgeR::dispCoxReid(dge$counts[top, , drop = FALSE], design,
    offset = edgeR::getOffset(dge), min.row.sum = 0, subset = NULL,
    nthreads = nthreads)
}

select_reference <- function(dge, batch, group = NULL, covariates = NULL,
                             explicit = NULL, nthreads = 1L) {
  rows <- lapply(levels(batch), function(candidate) {
    idx <- batch == candidate
    local_design <- build_local_reference_design(sum(idx),
      if (is.null(group)) NULL else group[idx],
      if (is.null(covariates)) NULL else covariates[idx, , drop = FALSE]
    )
    local <- dge[, idx, keep.lib.sizes = TRUE]
    keep <- rowSums(local$counts) > 0
    eligible <- sum(idx) > 1L
    fit <- if (!eligible || sum(keep) < 2L) NULL else try(
      common_dispersion(local[keep, , keep.lib.sizes = TRUE],
        local_design$matrix, nthreads),
      silent = TRUE)
    score <- if (is.null(fit) || inherits(fit, "try-error") ||
      !is.finite(fit)) Inf else fit
    data.frame(
      batch = candidate, samples = sum(idx), reference_score = score,
      local_formula = local_design$formula,
      local_columns = paste(colnames(local_design$matrix), collapse = ","),
      dropped_columns = local_design$dropped_columns,
      missing_levels = local_design$missing_levels,
      unexplained_biology = local_design$unexplained_biology,
      fallback = local_design$fallback,
      fallback_reason = local_design$fallback_reason,
      residual_df = local_design$residual_df,
      reference_eligible = eligible,
      stringsAsFactors = FALSE
    )
  })
  data <- do.call(rbind, rows)
  if (all(!is.finite(data$reference_score))) {
    abort_combatrefql("combatrefql_reference_error",
      "The variation of no batch could be estimated.",
      "*" = "Ensure each batch has replicated, non-zero raw counts.", stage = "reference")
  }
  ordered <- data$batch[order(data$reference_score)]
  scores <- sort(data$reference_score)
  data$selected <- data$batch == (explicit %||% ordered[1L])
  data$second_best <- is.null(explicit) & data$batch == ordered[2L]
  data$score_margin <- if (is.null(explicit)) scores[2L] - scores[1L] else NA_real_
  data$selection_method <- if (is.null(explicit))
    "automatic_biologically_adjusted_minimum_nb_dispersion" else "explicit"
  data <- data[reference_table_columns]
  list(reference = data$batch[data$selected], batches = data)
}

# The NB dispersion of every batch, as scored for the reference. A batch that could
# not be scored, or whose score contains biology, borrows the median of the others.
batch_dispersion <- function(batches, reference) {
  scored <- is.finite(batches$reference_score)
  if (any(scored & !batches$unexplained_biology))
    scored <- scored & !batches$unexplained_biology
  value <- ifelse(scored, batches$reference_score,
    stats::median(batches$reference_score[scored]))
  value <- pmin(pmax(value, 1e-4), 4)
  data.frame(batch = batches$batch, reference_batch = reference,
    dispersion = value, multiplier = value / value[batches$batch == reference],
    status = ifelse(scored, "estimated", "borrowed"), stringsAsFactors = FALSE)
}
