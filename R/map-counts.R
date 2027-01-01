# adjusted = exp(-batch effect) * spread counts
#
# spread_counts() widens what the biology does not explain within a source batch
# and leaves the fitted group means alone. The spread makes an ordinary analysis
# of the adjusted counts about as uncertain as the full model, which knows that
# the batch effects were estimated. It never shrinks the noise.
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

  # Counts relative to their fitted means, on one working scale throughout.
  mu <- pmax(fit$fitted.values, 1e-4)
  weights <- working_weights(fit, dispersion$dispersion)
  relative <- y / mu
  groups <- lapply(sources, function(source) {
    samples <- which(batch == source)
    local <- designs$naive[samples, , drop = FALSE]
    terms <- qr(local)
    list(samples = samples,
      design = local[, terms$pivot[seq_len(terms$rank)], drop = FALSE])
  })
  within <- matrix(0, genes, ncol(y))
  for (group in groups) within[, group$samples] <- gene_residuals(group$design,
    weights[, group$samples, drop = FALSE],
    relative[, group$samples, drop = FALSE])
  linear <- log(mu) - as.matrix(edgeR::expandAsMatrix(fit$offset, dim(mu))) -
    effect
  noise <- function(spread) rowSums(weights *
    gene_residuals(designs$naive, weights, linear + spread)^2)
  n <- ncol(y)
  p <- ncol(designs$naive)
  total <- rowSums(weights * (relative - 1)^2)
  wanted <- uncertainty * total * (n - p) / (n - p - length(sources))
  available <- rowSums(weights * within^2)
  start <- noise(relative)
  # Genes without any spread of their own in the source batches cannot carry more.
  widen <- which(wanted > start & available > 1e-8 * total)
  factor <- rep(1, genes)
  # shortcut: 10 caps the noise of designs that are almost confounded, where a
  # batch has too little spread of its own to carry it.
  factor[widen] <- pmin(sqrt(1 + ((wanted - start) / available)[widen]), 10)
  # Keeping counts positive costs some spread, so the factor is raised to match.
  for (step in seq_len(4L)) {
    spread <- spread_counts(relative, within, factor, weights, groups)
    reached <- noise(spread)
    gain <- ((wanted - start) / (reached - start))[widen]
    gain[!is.finite(gain) | gain <= 0] <- 1
    factor[widen] <- pmin(sqrt(1 + (factor[widen]^2 - 1) * gain), 10)
  }
  spread <- spread_counts(relative, within, factor, weights, groups)
  short <- wanted > 1.25 * noise(spread)

  moved <- batch != reference
  mapped <- exp(-effect) * spread * mu
  cells <- split(seq_len(n), list(batch, apply(designs$naive, 1L, paste,
    collapse = " ")), drop = TRUE)
  for (samples in cells) mapped[, samples] <-
    round_keeping_sums(mapped[, samples, drop = FALSE])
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
    overconfident = mean(short[valid]),
    failures = if (length(failures)) do.call(rbind, failures) else
      data.frame(gene = character(), source_batch = character(),
        class = character(), message = character()))
}

# Moves every count of the source batches away from its group mean. Moves up are
# added; moves down are applied as a ratio, so that no count becomes negative.
# Each batch is then rescaled to the group means it had.
spread_counts <- function(relative, within, factor, weights, groups) {
  move <- (factor - 1) * within
  down <- which(move < 0)
  spread <- relative + move
  spread[down] <- relative[down]^2 / pmax(relative[down] - move[down], 1e-8)
  for (group in groups) {
    samples <- group$samples
    fitted <- function(x) x[, samples, drop = FALSE] - gene_residuals(group$design,
      weights[, samples, drop = FALSE], x[, samples, drop = FALSE])
    ratio <- fitted(relative) / fitted(spread)
    ratio[!is.finite(ratio) | ratio <= 0] <- 1
    spread[, samples] <- spread[, samples] * ratio
  }
  spread
}

# Rounds every row so that its sum is rounded too. A gene that is nearly silent in
# the reference has adjusted counts below one half; rounding each of them would
# erase it from a whole group.
round_keeping_sums <- function(x) {
  low <- floor(x)
  fraction <- x - low
  missing <- round(rowSums(fraction))
  place <- order(row(x), -fraction)
  rank <- integer(length(x))
  rank[place] <- rep(seq_len(ncol(x)), nrow(x))
  low + (rank <= missing)
}
