estimate_gene_dispersion <- function(dge, design) {
  # edgeR's grid with its default spacing, stopped at 0.1 * 2^6 = 6.4 because
  # dispersions are capped at 4 below.
  estimated <- tryCatch(edgeR::estimateDisp(dge, design = design,
      robust = TRUE, trend.method = "locfit", grid.range = c(-10, 6),
      grid.length = 17), error = function(error)
        abort_combatrefql("combatrefql_statistical_error",
          sprintf("Batch-dispersion baseline estimation failed: %s",
            conditionMessage(error)), stage = "dispersion"))
  baseline <- estimated$tagwise.dispersion
  fallback <- estimated$trended.dispersion %||% estimated$common.dispersion
  if (length(fallback) == 1L) fallback <- rep(fallback, length(baseline))
  baseline[!is.finite(baseline) | baseline <= 0] <-
    fallback[!is.finite(baseline) | baseline <= 0]
  pmin(pmax(as.numeric(baseline), 1e-8), 4)
}

fit_gene_means <- function(dge, design, dispersion, nthreads = 1L) {
  tryCatch(edgeR::glmFit(dge, design, dispersion = dispersion,
      prior.count = 0, nthreads = nthreads)$fitted.values,
    error = function(error) abort_combatrefql("combatrefql_statistical_error",
      sprintf("Preliminary mean fitting failed: %s", conditionMessage(error)),
      stage = "dispersion"))
}

estimate_batch_dispersion <- function(dge, batch, reference, baseline, fitted,
                                      information) {
  genes <- rownames(dge$counts)
  names(baseline) <- genes
  batches <- levels(batch)
  total_precision <- colSums(information$precision)
  if (!is.finite(total_precision[reference]) || total_precision[reference] <= 0)
    abort_combatrefql("combatrefql_statistical_error",
      "The reference batch has zero effective dispersion information.",
      "*" = "Choose a reference batch with replicated residual information.",
      stage = "dispersion", reference_batch = reference)

  raw <- stats::setNames(numeric(length(batches)), batches)
  status <- stats::setNames(rep("estimated", length(batches)), batches)
  convergence <- stats::setNames(rep(TRUE, length(batches)), batches)
  iterations <- stats::setNames(integer(length(batches)), batches)
  for (b in batches) {
    if (!is.finite(total_precision[b]) || total_precision[b] <= 0) {
      raw[b] <- NA_real_
      status[b] <- "not_estimable"
      next
    }
    idx <- batch == b
    counts <- dge$counts[, idx, drop = FALSE]
    means <- fitted[, idx, drop = FALSE]
    # NB log-likelihood without the terms that do not depend on phi. Faster than
    # dnbinom(); lgamma() differences are accurate because edgeR's grid keeps the
    # baseline near 1e-4 or above.
    objective <- function(log_multiplier) {
      phi <- baseline * exp(log_multiplier)
      size <- 1 / phi
      ll <- rowMeans(lgamma(counts + size) -
        (counts + size) * log1p(means * phi) + counts * log(phi)) - lgamma(size)
      -sum(information$precision[, b] * ll, na.rm = TRUE)
    }
    opt <- stats::optim(0, objective, method = "Brent",
      lower = -log(10), upper = log(10))
    raw[b] <- opt$par
    convergence[b] <- opt$convergence == 0L
    iterations[b] <- unname(opt$counts[["function"]])
    if (!convergence[b]) status[b] <- "not_converged"
  }
  raw[status == "not_estimable"] <- raw[reference]
  shifts <- raw - raw[reference]
  shifts[reference] <- 0
  shifts[status == "not_estimable"] <- 0
  max_multiplier <- max(exp(shifts))
  baseline <- pmax(pmin(baseline * exp(raw[reference]),
    4 / max_multiplier), 1e-8 / min(exp(shifts)))

  multipliers <- exp(shifts)
  phi_reference <- baseline
  dispersion <- outer(phi_reference, multipliers[as.character(batch)], `*`)
  dimnames(dispersion) <- dimnames(dge$counts)
  rows <- lapply(batches, function(b) data.frame(
    gene = genes, batch = b, reference_batch = reference,
    baseline_dispersion = baseline,
    reference_dispersion = phi_reference,
    source_dispersion = baseline * multipliers[b],
    d_batch = unname(shifts[b]), multiplier = unname(multipliers[b]),
    design_residual_information = information$design_only$
      design_residual_information[match(b, information$design_only$batch)],
    weighted_residual_information = information$weighted[, b],
    precision_weight = information$precision[, b],
    precision_formula = information$formula,
    estimable = status[b] != "not_estimable", status = unname(status[b]),
    converged = unname(convergence[b]), iterations = unname(iterations[b]),
    stringsAsFactors = FALSE))
  list(dispersion = dispersion, reference = phi_reference,
    shifts = shifts, multipliers = multipliers,
    diagnostics = do.call(rbind, rows))
}
