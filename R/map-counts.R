# adjusted = exp(-batch effect) * (count + (factor - 1) * residual)
#
# The residual is what the biology does not explain within a source batch, so
# spreading it leaves the fitted group means alone. `factor` makes an ordinary
# analysis of the adjusted counts about as uncertain as the full model, which
# knows that the batch effects were estimated. It never shrinks the noise.
map_counts <- function(counts, keep, batch, reference, fit, contrasts,
                       dispersion, uncertainty) {
  adjusted <- counts
  supported <- which(keep)
  genes <- length(supported)
  y <- counts[supported, , drop = FALSE]
  sources <- setdiff(levels(batch), reference)
  designs <- naive_design(fit$design, batch, sources)
  delta <- matrix(contrasts$posterior_delta, genes)
  effect <- delta %*% t(designs$source)

  # Relative residuals, one working scale for all three sums of squares.
  mu <- pmax(fit$fitted.values, 1e-4)
  weights <- working_weights(fit, dispersion$dispersion)
  relative <- (y - mu) / mu
  within <- matrix(0, genes, ncol(y))
  for (source in sources) {
    samples <- which(batch == source)
    local <- designs$naive[samples, , drop = FALSE]
    terms <- qr(local)
    local <- local[, terms$pivot[seq_len(terms$rank)], drop = FALSE]
    within[, samples] <- gene_residuals(local, weights[, samples, drop = FALSE],
      relative[, samples, drop = FALSE])
  }
  after <- gene_residuals(designs$naive, weights, log(mu) -
    as.matrix(edgeR::expandAsMatrix(fit$offset, dim(mu))) - effect + relative)
  n <- ncol(y)
  p <- ncol(designs$naive)
  wanted <- uncertainty * rowSums(weights * relative^2) *
    (n - p) / (n - p - length(sources))
  excess <- (wanted - rowSums(weights * after^2)) / rowSums(weights * within^2)
  # shortcut: 10 caps the noise of designs that are almost confounded, where a
  # batch has too little spread of its own to carry it.
  factor <- pmin(sqrt(1 + pmax(excess, 0)), 10)
  factor[is.na(factor)] <- 1

  moved <- batch != reference
  # Adding 0 turns negative zeros, which edgeR cannot divide by, into zeros.
  mapped <- pmax(round(exp(-effect) * (y + (factor - 1) * within * mu)), 0) + 0
  mapping <- list()
  failures <- list()
  failed <- matrix(FALSE, genes, length(sources))
  for (j in seq_along(sources)) {
    samples <- batch == sources[j]
    failed[, j] <- !contrasts$valid[contrasts$source_batch == sources[j]] |
      rowSums(!is.finite(mapped[, samples, drop = FALSE])) > 0
    if (any(failed[, j])) failures[[j]] <- data.frame(
      gene = rownames(y)[failed[, j]], source_batch = sources[j],
      class = "combatrefql_mapping_error",
      message = "The batch effect or an adjusted count is not finite.",
      stringsAsFactors = FALSE)
  }
  valid <- rowSums(failed) == 0
  adjusted[supported[valid], moved] <- mapped[valid, moved, drop = FALSE]
  storage.mode(adjusted) <- "double"
  for (j in seq_along(sources)) {
    samples <- batch == sources[j]
    before <- y[valid, samples, drop = FALSE]
    after <- mapped[valid, samples, drop = FALSE]
    mapping[[j]] <- data.frame(source_batch = sources[j],
      reference_batch = reference, genes_attempted = genes,
      genes_adjusted = sum(!failed[, j]), genes_failed = sum(failed[, j]),
      zero_to_positive = sum(before == 0 & after > 0),
      positive_to_zero = sum(before > 0 & after == 0),
      stringsAsFactors = FALSE)
  }
  if (!identical(adjusted[, !moved, drop = FALSE], counts[, !moved, drop = FALSE]))
    abort_combatrefql("combatrefql_internal_error",
      "Reference-batch counts changed during mapping.", stage = "mapping")
  noise_factor <- rep(NA_real_, nrow(counts))
  noise_factor[supported[valid]] <- factor[valid]
  list(counts = adjusted, mapping = do.call(rbind, mapping),
    mapping_valid = valid, noise_factor = noise_factor,
    failures = if (length(failures)) do.call(rbind, failures) else
      data.frame(gene = character(), source_batch = character(),
        class = character(), message = character()))
}
