# Mean and covariance across genes of the true batch effects, by moments. The
# noisiest quarter of the genes and outliers are left out.
batch_effect_prior <- function(delta, covariance) {
  q <- ncol(delta)
  none <- list(mean = rep(0, q), covariance = diag(Inf, q),
    status = "insufficient_genes")
  noise <- rowSums(covariance[, 1L + (q + 1L) * (seq_len(q) - 1L), drop = FALSE])
  valid <- is.finite(rowSums(delta)) & is.finite(noise) & noise > 0
  if (sum(valid) < 2L) return(none)
  use <- valid & noise <= stats::quantile(noise[valid], 0.75)
  mean <- apply(delta[use, , drop = FALSE], 2L, stats::median)
  centred <- abs(sweep(delta, 2L, mean))
  limit <- 4 * apply(delta[use, , drop = FALSE], 2L, stats::mad)
  inside <- use & rowSums(sweep(centred, 2L, limit, ">")) %in% 0
  if (sum(inside) >= 2L) use <- inside
  centred <- sweep(delta[use, , drop = FALSE], 2L, mean)
  spread <- eigen(crossprod(centred) / sum(use) -
    matrix(colMeans(covariance[use, , drop = FALSE]), q), symmetric = TRUE)
  list(mean = mean, status = if (all(spread$values <= 0)) "zero_prior_variance"
    else "estimated", covariance = spread$vectors %*%
      (pmax(spread$values, 1e-6) * t(spread$vectors)))
}

# Shrinks all batch effects of a gene together toward the average effect, and
# returns how uncertain the biology stays (`uncertainty`): the largest ratio, over
# all comparisons, of its variance to the variance that an analysis of the
# adjusted counts would assume. `phi` holds the NB dispersion of every sample.
shrink_batch_effects <- function(fit, phi, batch, reference,
                                 compared) {
  sources <- setdiff(levels(batch), reference)
  split_design <- naive_design(fit$design, batch, sources)
  naive <- split_design$naive
  full <- cbind(naive, split_design$source)
  p <- ncol(naive)
  q <- length(sources)
  k <- p + q
  genes <- nrow(fit$fitted.values)
  effect <- p + seq_len(q)
  at <- function(i, j = i) as.vector(outer(i, k * (j - 1L), `+`))

  # Every matrix has one gene per row; see design_products().
  weights <- working_weights(fit$fitted.values, phi) / fit$s2.post
  information <- gene_information(full, weights)
  raw <- invert_information(information)
  # edgeR's own coefficients are infinite for a group without counts. These are
  # finite, and such a group has next to no weight in them.
  linear <- linear_predictor(fit)
  delta <- gene_product(raw, (weights * linear) %*% full)[, effect, drop = FALSE]
  prior <- batch_effect_prior(delta, raw[, at(effect), drop = FALSE])
  noise <- raw[, at(effect), drop = FALSE]
  shrunken <- if (prior$status == "insufficient_genes")
    list(mean = delta, covariance = noise) else
    shrink_to_prior(delta, noise, prior)
  estimate <- shrunken$mean
  variance <- shrunken$covariance[, 1L + (q + 1L) * (seq_len(q) - 1L), drop = FALSE]

  uncertainty <- rep(1, genes)
  compared <- match(compared, colnames(naive)[-1L]) + 1L
  if (length(compared)) {
    later <- joint_means(fit, phi, split_design, estimate)$later / fit$s2.post
    assumed <- inverse_information(naive, later)
    # What is learned about the batch effects carries over to the biology.
    c <- length(compared)
    link <- gene_matrix_product(raw[, at(compared, effect), drop = FALSE],
      invert_information(noise), c, q, q)
    a <- raw[, at(compared), drop = FALSE] + gene_matrix_product(
      gene_matrix_product(link, shrunken$covariance - noise, c, q, q),
      link[, transposed(c, q), drop = FALSE], c, q, c)
    b <- assumed[, as.vector(outer(compared, p * (compared - 1L), `+`)),
      drop = FALSE]
    # The gene variance behind these is estimated too: the variance of a t
    # distribution is df / (df - 2) times that of a normal one.
    df <- fit$df.prior + fit$df.residual
    uncertainty <- largest_ratio(a, b, c) / (1 - 2 / pmax(df, 3))
  }
  rows <- lapply(seq_len(q), function(j) {
    valid <- is.finite(estimate[, j]) & is.finite(variance[, j])
    ql_variance <- unname(raw[, at(effect[j])])
    data.frame(gene = rownames(fit$fitted.values), source_batch = sources[j],
      reference_batch = reference, raw_delta = delta[, j],
      ql_variance = ql_variance, ql_se = sqrt(ql_variance),
      prior_mean = prior$mean[j], prior_variance = prior$covariance[j, j],
      shrinkage_weight = pmin(pmax(1 - variance[, j] / ql_variance, 0), 1),
      posterior_delta = estimate[, j], posterior_se = sqrt(variance[, j]),
      valid = valid, status = prior$status, stringsAsFactors = FALSE)
  })
  list(contrasts = do.call(rbind, rows), uncertainty = unname(uncertainty))
}

# Posterior mean and covariance of the batch effects of every gene. The prior is a
# Student t with 1 degree of freedom, so that genes that stand out are not pulled to
# the average: a normal prior whose scale has an inverse-gamma prior, cut off at 1.
# The results are averages over the scale, so they include its uncertainty.
shrink_to_prior <- function(delta, noise, prior) {
  q <- ncol(delta)
  log_scale <- seq(0, log(1e8), by = log(2) / 2)
  log_prior <- -(log_scale + exp(-log_scale)) / 2
  log_prior[1L] <- log_prior[1L] - log(2) # half a step at the cut-off
  # In units of the prior, one rotation per gene makes its effects independent
  # for every scale.
  root <- chol(prior$covariance)
  whiten <- backsolve(root, diag(q), transpose = TRUE)
  rotation <- gene_eigen(noise %*% t(whiten %x% whiten), q)
  effect <- gene_product(rotation$vectors[, transposed(q, q), drop = FALSE],
    sweep(delta, 2L, prior$mean) %*% t(whiten))
  log_density <- vapply(seq_along(log_scale), function(s) {
    variance <- rotation$values + exp(log_scale[s])
    log_prior[s] - 0.5 * rowSums(log(variance) + effect^2 / variance)
  }, numeric(nrow(delta)))
  dim(log_density) <- c(nrow(delta), length(log_scale))
  weight <- exp(log_density - do.call(pmax, as.data.frame(log_density)))
  weight <- weight / rowSums(weight)

  # The share of each effect that is kept, per scale and on average.
  kept <- lapply(seq_len(q), function(j)
    1 / (1 + outer(rotation$values[, j], exp(-log_scale))))
  average <- vapply(kept, function(x) rowSums(weight * x), numeric(nrow(delta)))
  dim(average) <- dim(delta)
  covariance <- matrix(0, nrow(delta), q * q)
  for (j in seq_len(q)) for (i in seq_len(q)) {
    between <- rowSums(weight * kept[[i]] * kept[[j]]) - average[, i] * average[, j]
    covariance[, i + q * (j - 1L)] <- between * effect[, i] * effect[, j] +
      (i == j) * rotation$values[, j] * average[, j]
  }
  back <- gene_matrix_product(
    matrix(t(root), nrow(delta), q * q, byrow = TRUE), rotation$vectors, q)
  list(mean = sweep(gene_product(back, effect * average), 2L, prior$mean, `+`),
    covariance = gene_matrix_product(gene_matrix_product(back, covariance, q),
      back[, transposed(q, q), drop = FALSE], q))
}

# The design without batch (`naive`), as an analysis of adjusted counts would use
# it, and one indicator per source batch (`source`). build_design() puts the batch
# columns first.
naive_design <- function(design, batch, sources) list(
  naive = cbind("(Intercept)" = 1, design[, -seq_len(nlevels(batch)), drop = FALSE]),
  source = vapply(sources, function(source) as.numeric(batch == source),
    numeric(length(batch))))

linear_predictor <- function(fit) log(pmax(fit$fitted.values, 1e-4)) -
  as.matrix(edgeR::expandAsMatrix(fit$offset, dim(fit$fitted.values)))

# The fitted means given batch effects `delta` (genes by source batches): as
# measured (`mean`) and in the reference space (`target`). `weights` belong to the
# model and `later` to an analysis of the adjusted counts, which knows a single
# dispersion.
joint_means <- function(fit, phi, designs, delta) {
  effect <- delta %*% t(designs$source)
  weights <- working_weights(fit$fitted.values, phi)
  biology <- gene_fitter(designs$naive, weights)(linear_predictor(fit) - effect)
  target <- pmax(exp(biology +
    as.matrix(edgeR::expandAsMatrix(fit$offset, dim(biology)))), 1e-4)
  mean <- target * exp(effect)
  list(mean = mean, target = target, weights = working_weights(mean, phi),
    later = working_weights(target, rep(base::mean(phi), ncol(target))))
}
