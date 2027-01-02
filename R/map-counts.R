# Moves the counts of the source batches into the reference space, so that an
# ordinary analysis of the adjusted counts, without batch, gives the result of the
# full model: the same estimates and about the same standard errors.
#
# 1. Every sample gets its fitted mean without the batch effect.
# 2. The group means of the source batches are shifted to make up for the chance
#    deviations of the reference, whose counts may not change.
# 3. What the model does not explain is widened by one factor per gene, because the
#    batch effects are estimates. The noise is never reduced.
map_counts <- function(counts, keep, batch, reference, fit, contrasts, phi,
                       uncertainty) {
  adjusted <- counts
  supported <- which(keep)
  genes <- length(supported)
  y <- counts[supported, , drop = FALSE]
  sources <- setdiff(levels(batch), reference)
  designs <- naive_design(fit$design, batch, sources)
  moved <- batch != reference
  means <- joint_means(fit, phi / fit$average.ql.dispersion, designs,
    matrix(contrasts$posterior_delta, genes))
  residual <- y / means$mean - 1
  n <- ncol(y)
  p <- ncol(designs$naive)
  wanted <- uncertainty * rowSums(means$weights * residual^2) * (n - p) /
    (n - p - length(sources))
  spread <- spread_counts(residual, means$later, designs$naive, batch, moved,
    wanted)

  mapped <- matrix(0, genes, ncol(y))
  mapped[, moved] <- spread$counts * means$target[, moved]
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
  noise_factor[supported[valid]] <- spread$factor[valid]
  list(counts = adjusted, mapping = do.call(rbind, mapping),
    mapping_valid = valid, noise_factor = noise_factor,
    overconfident = mean(spread$short[valid]),
    failures = if (length(failures)) do.call(rbind, failures) else
      data.frame(gene = character(), source_batch = character(),
        class = character(), message = character()))
}

# The adjusted counts of the samples in `moved`, relative to their target means.
# `wanted` is the residual sum of squares that a later analysis should find.
spread_counts <- function(residual, weights, design, batch, moved, wanted) {
  w <- weights[, moved, drop = FALSE]
  independent <- function(x) {
    terms <- qr(x)
    terms$pivot[seq_len(terms$rank)]
  }
  fits <- lapply(split(seq_len(sum(moved)), droplevels(batch[moved])),
    function(samples) {
      local <- design[moved, , drop = FALSE][samples, , drop = FALSE]
      list(samples = samples, fitted = gene_fitter(
        local[, independent(local), drop = FALSE], w[, samples, drop = FALSE]))
    })
  within_batch <- function(x) {
    for (fit in fits) x[, fit$samples] <- fit$fitted(x[, fit$samples, drop = FALSE])
    x
  }

  # An analysis of all samples has its estimates where the weighted residuals add
  # up to zero for every term. The reference has its share; the others cancel it.
  terms <- independent(design[moved, , drop = FALSE])
  local <- design[moved, terms, drop = FALSE]
  inverse <- inverse_information(local, w)
  kept <- weights[, !moved, drop = FALSE] * residual[, !moved, drop = FALSE]
  explained <- within_batch(residual[, moved, drop = FALSE])
  excess <- kept %*% design[!moved, terms, drop = FALSE] +
    (w * explained) %*% local
  centre <- explained - gene_product(inverse, excess) %*% t(local)
  centre <- 1 + pmin(pmax(centre, -0.8), 4)

  noise <- residual[, moved, drop = FALSE] - explained
  fixed <- rowSums(kept * residual[, !moved, drop = FALSE]) +
    rowSums(w * (centre - 1)^2)
  room <- pmax(wanted - fixed, 0)
  available <- rowSums(w * noise^2)
  # Rounding error is not spread.
  available[available < 1e-8 * wanted] <- 0
  # shortcut: 10 caps the noise of designs that are almost confounded, where the
  # source batches have too little spread of their own to carry it.
  limited <- function(factor) pmin(pmax(ifelse(is.finite(factor), factor, 1), 1), 10)
  factor <- limited(sqrt(room / available))
  # Counts cannot be negative, which costs some spread: raise the factor to match.
  # Keeping them above zero would make the noise lopsided and later tests too sure.
  for (step in seq_len(5L)) {
    counts <- pmax(centre + factor * noise, 0)
    counts <- counts * centre / pmax(centre + within_batch(counts - centre), 1e-6)
    reached <- rowSums(w * (counts - centre)^2)
    if (step < 5L) factor <- limited(factor * sqrt(room / reached) / (available > 0))
  }
  list(counts = counts, factor = factor, short = room > 1.25 * reached)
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
