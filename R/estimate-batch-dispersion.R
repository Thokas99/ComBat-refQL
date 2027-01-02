# One NB dispersion per batch for all genes. Differences between genes are left to
# the gene-wise quasi-likelihood dispersion.
estimate_batch_dispersion <- function(dge, batch, reference, fitted,
                                      information) {
  genes <- rownames(dge$counts)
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
  for (b in batches) {
    if (!is.finite(total_precision[b]) || total_precision[b] <= 0) {
      raw[b] <- NA_real_
      status[b] <- "not_estimable"
      next
    }
    idx <- batch == b
    all_counts <- dge$counts[, idx, drop = FALSE]
    # NB log-likelihood without the terms that do not depend on phi. Faster than
    # dnbinom(); lgamma() differences are accurate because phi is at least 1e-4.
    objective <- function(log_phi, rows = seq_along(genes)) {
      counts <- all_counts[rows, , drop = FALSE]
      means <- fitted[rows, idx, drop = FALSE]
      phi <- exp(log_phi)
      size <- 1 / phi
      ll <- rowMeans(lgamma(counts + size) -
        (counts + size) * log1p(means * phi) + counts * log(phi)) - lgamma(size)
      -sum(information$precision[rows, b] * ll, na.rm = TRUE)
    }
    limits <- log(c(1e-4, 4))
    # Every eighth gene finds the place, a parabola through all genes refines it.
    near <- stats::optimize(objective, limits, tol = 1e-3,
      rows = seq(1L, length(genes), by = 8L))$minimum
    around <- vapply(near + c(-0.1, 0, 0.1), objective, numeric(1))
    curvature <- around[1L] - 2 * around[2L] + around[3L]
    step <- 0.05 * (around[1L] - around[3L]) / curvature
    raw[b] <- if (curvature > 0 && abs(step) < 0.1) near + step else
      stats::optimize(objective, limits, tol = 1e-3)$minimum
    convergence[b] <- raw[b] > limits[1L] + 0.01 && raw[b] < limits[2L] - 0.01
    if (!convergence[b]) status[b] <- "at_search_limit"
  }
  raw[status == "not_estimable"] <- raw[reference]
  shifts <- raw - raw[reference]
  shifts[reference] <- 0
  shifts[status == "not_estimable"] <- 0
  multipliers <- exp(shifts)
  phi_reference <- stats::setNames(rep(exp(raw[[reference]]), length(genes)), genes)
  dispersion <- outer(phi_reference, multipliers[as.character(batch)], `*`)
  dimnames(dispersion) <- dimnames(dge$counts)
  rows <- lapply(batches, function(b) data.frame(
    gene = genes, batch = b, reference_batch = reference,
    reference_dispersion = phi_reference,
    source_dispersion = phi_reference * multipliers[b],
    d_batch = unname(shifts[b]), multiplier = unname(multipliers[b]),
    design_residual_information = information$design_only$
      design_residual_information[match(b, information$design_only$batch)],
    weighted_residual_information = information$weighted[, b],
    precision_weight = information$precision[, b],
    estimable = status[b] != "not_estimable", status = unname(status[b]),
    converged = unname(convergence[b]),
    stringsAsFactors = FALSE))
  list(dispersion = dispersion, reference = phi_reference,
    shifts = shifts, multipliers = multipliers,
    diagnostics = do.call(rbind, rows))
}
