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
      fitted = gene_fitter(local[, terms$pivot[seq_len(terms$rank)], drop = FALSE],
        weights[, samples, drop = FALSE]))
  })
  within <- matrix(0, genes, ncol(y))
  for (group in groups) {
    local <- relative[, group$samples, drop = FALSE]
    within[, group$samples] <- local - group$fitted(local)
  }
  fitted <- gene_fitter(designs$naive, weights)
  linear <- log(mu) - as.matrix(edgeR::expandAsMatrix(fit$offset, dim(mu))) -
    effect
  linear <- linear - fitted(linear)
  noise <- function(spread, rows) rowSums(weights[rows, , drop = FALSE] *
    (linear[rows, , drop = FALSE] + spread - fitted(spread, rows))^2)
  n <- ncol(y)
  p <- ncol(designs$naive)
  total <- rowSums(weights * (relative - 1)^2)
  wanted <- uncertainty * total * (n - p) / (n - p - length(sources))
  available <- rowSums(weights * within^2)
  start <- noise(relative, seq_len(genes))
  # Genes without any spread of their own in the source batches cannot carry more.
  widen <- which(wanted > start & available > 1e-8 * total)
  factor <- rep(1, genes)
  # shortcut: 10 caps the noise of designs that are almost confounded, where a
  # batch has too little spread of its own to carry it.
  factor[widen] <- pmin(sqrt(1 + ((wanted - start) / available)[widen]), 10)
  # Keeping counts positive costs some spread, so the factor is raised to match.
  # Only genes whose factor still moves are spread again.
  spread <- spread_counts(relative, within, factor, groups, seq_len(genes))
  reached <- noise(spread, seq_len(genes))
  active <- widen
  for (step in seq_len(4L)) {
    if (!length(active)) break
    gain <- ((wanted - start) / (reached - start))[active]
    gain[!is.finite(gain) | gain <= 0] <- 1
    updated <- pmin(sqrt(1 + (factor[active]^2 - 1) * gain), 10)
    moving <- abs(updated / factor[active] - 1) >= 1e-2
    factor[active] <- updated
    again <- spread_counts(relative, within, factor, groups, active)
    spread[active, ] <- again
    reached[active] <- noise(again, active)
    active <- active[which(moving)]
  }
  short <- wanted > 1.25 * reached

  moved <- batch != reference
  mapped <- exp(-effect) * spread * mu
  # Reference samples are never read, so only the others are rounded.
  cells <- split(which(moved), list(batch[moved], apply(designs$naive, 1L,
    paste, collapse = " ")[moved]), drop = TRUE)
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
# Each batch is then rescaled to the group means it had. Samples outside `groups`
# (the reference) stay as they are. Returns the genes in `rows`.
spread_counts <- function(relative, within, factor, groups, rows) {
  spread <- relative[rows, , drop = FALSE]
  factor <- factor[rows]
  for (group in groups) {
    samples <- group$samples
    local <- spread[, samples, drop = FALSE]
    deviation <- within[rows, samples, drop = FALSE]
    move <- (factor - 1) * deviation
    down <- (move - abs(move)) / 2
    moved <- local^2 / pmax(local - down, 1e-8) + (move - down)
    ratio <- (local - deviation) / group$fitted(moved, rows)
    ratio[!is.finite(ratio) | ratio <= 0] <- 1
    spread[, samples] <- moved * ratio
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
