# Row-wise log|X' diag(w) X| by elimination on the upper triangles.
log_determinants <- function(design, w) {
  k <- ncol(design)
  upper <- which(upper.tri(diag(k), diag = TRUE), arr.ind = TRUE)
  at <- matrix(0L, k, k)
  at[upper] <- seq_len(nrow(upper))
  a <- w %*% (design[, upper[, 1L], drop = FALSE] *
    design[, upper[, 2L], drop = FALSE])
  out <- 0
  for (j in seq_len(k)) {
    pivot <- a[, at[j, j]]
    out <- out + log(pivot)
    for (col in j + seq_len(k - j)) {
      ratio <- a[, at[j, col]] / pivot
      for (row in (j + 1L):col)
        a[, at[row, col]] <- a[, at[row, col]] - a[, at[j, row]] * ratio
    }
  }
  out
}

# edgeR::estimateDisp(robust = TRUE) with the means fitted once, instead of once
# per grid point: they barely depend on the dispersion.
estimate_gene_dispersion <- function(dge, design, nthreads = 1L) {
  tryCatch({
    theta <- seq(-10, 6, length.out = 13)
    grid <- 0.1 * 2^theta
    fitted <- edgeR::glmFit(dge, design, dispersion = 0.05, prior.count = 0,
      nthreads = nthreads)$fitted.values
    ave <- edgeR::aveLogCPM(dge)
    # As in edgeR, genes with hardly any counts take the trend at low abundance.
    used <- rowSums(dge$counts) >= 5
    y <- dge$counts[used, , drop = FALSE]
    mu <- fitted[used, , drop = FALSE]
    values <- unique(as.vector(y))
    at <- match(y, values)
    # The Cox-Reid term is smooth enough to interpolate from fewer points.
    nodes <- seq(-10, 6, length.out = 9)
    determinants <- vapply(0.1 * 2^nodes, function(phi)
      log_determinants(design, pmax(mu / (1 + mu * phi), 1e-4)),
      numeric(nrow(y)))
    basis <- apply(diag(length(nodes)), 2L, function(node)
      stats::spline(nodes, node, xout = theta)$y)
    likelihood <- vapply(grid, function(phi) {
      size <- 1 / phi
      term <- lgamma(values + size) - lgamma(size) + values * log(phi)
      .rowSums(term[at] - (y + size) * log1p(mu * phi), nrow(y), ncol(y))
    }, numeric(nrow(y))) - 0.5 * determinants %*% t(basis)

    trend <- edgeR::WLEB(theta, likelihood, covariate = ave[used],
      overall = FALSE, individual = FALSE, m0.out = TRUE)
    trended <- 0.1 * 2^trend$trend
    zero <- y == 0 & mu < 1e-4
    df <- rep(ncol(y) - ncol(design), nrow(y))
    for (g in which(rowSums(zero) > 0)) {
      observed <- !zero[g, ]
      df[g] <- sum(observed) - qr(design[observed, , drop = FALSE])$rank
    }
    deviance <- edgeR::nbinomDeviance(y, mu, trended)
    prior <- limma::squeezeVar(ifelse(df > 0, deviance / df, 0), df = df,
      covariate = ave[used], robust = TRUE)$df.prior
    tagwise <- 0.1 * 2^edgeR::WLEB(theta, likelihood,
      prior.n = pmin(prior / (ncol(y) - ncol(design)), 1e6),
      covariate = ave[used], overall = FALSE, trend = FALSE,
      m0 = trend$shared.loglik)$individual
    dispersion <- rep(trended[which.min(ave[used])], nrow(dge$counts))
    dispersion[used] <- ifelse(is.finite(tagwise), tagwise, trended)
    list(dispersion = pmin(pmax(dispersion, 1e-8), 4), fitted = fitted)
  }, error = function(error)
    abort_combatrefql("combatrefql_statistical_error",
      sprintf("Batch-dispersion baseline estimation failed: %s",
        conditionMessage(error)), stage = "dispersion"))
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
  for (b in batches) {
    if (!is.finite(total_precision[b]) || total_precision[b] <= 0) {
      raw[b] <- NA_real_
      status[b] <- "not_estimable"
      next
    }
    idx <- batch == b
    all_counts <- dge$counts[, idx, drop = FALSE]
    # NB log-likelihood without the terms that do not depend on phi. Faster than
    # dnbinom(); lgamma() differences are accurate because edgeR's grid keeps the
    # baseline near 1e-4 or above.
    objective <- function(log_multiplier, rows = seq_along(genes)) {
      counts <- all_counts[rows, , drop = FALSE]
      means <- fitted[rows, idx, drop = FALSE]
      phi <- baseline[rows] * exp(log_multiplier)
      size <- 1 / phi
      ll <- rowMeans(lgamma(counts + size) -
        (counts + size) * log1p(means * phi) + counts * log(phi)) - lgamma(size)
      -sum(information$precision[rows, b] * ll, na.rm = TRUE)
    }
    limits <- c(-1, 1) * log(10)
    # Every eighth gene finds the place, a parabola through all genes refines it.
    near <- stats::optimize(objective, limits, tol = 1e-3,
      rows = seq(1L, length(genes), by = 8L))$minimum
    around <- vapply(near + c(-0.1, 0, 0.1), objective, numeric(1))
    curvature <- around[1L] - 2 * around[2L] + around[3L]
    step <- 0.05 * (around[1L] - around[3L]) / curvature
    raw[b] <- if (curvature > 0 && abs(step) < 0.1) near + step else
      stats::optimize(objective, limits, tol = 1e-3)$minimum
    convergence[b] <- abs(raw[b]) < log(10) - 0.01
    if (!convergence[b]) status[b] <- "at_search_limit"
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
    reference_dispersion = phi_reference,
    source_dispersion = baseline * multipliers[b],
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
