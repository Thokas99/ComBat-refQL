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
  phi <- phi / fit$average.ql.dispersion
  weights <- working_weights(fit$fitted.values, phi) / fit$s2.post
  information <- gene_information(full, weights)
  raw <- invert_information(information)
  # edgeR's own coefficients are infinite for a group without counts. These are
  # finite, and such a group has next to no weight in them.
  linear <- linear_predictor(fit)
  delta <- gene_product(raw, (weights * linear) %*% full)[, effect, drop = FALSE]
  prior <- batch_effect_prior(delta, raw[, at(effect), drop = FALSE])
  precision <- matrix(0, genes, q * q)
  if (prior$status != "insufficient_genes") {
    centred <- sweep(delta, 2L, prior$mean)
    longer <- tail_scale(centred, raw[, at(effect), drop = FALSE],
      prior$covariance)
    precision <- outer(1 / longer, as.vector(solve(prior$covariance)))
  }
  posterior_information <- information
  posterior_information[, at(effect)] <-
    posterior_information[, at(effect)] + precision
  posterior <- invert_information(posterior_information)
  # Posterior mean = raw estimate pulled by the prior precision.
  pull <- gene_product(precision, sweep(-delta, 2L, prior$mean, `+`))
  estimate <- delta + gene_product(posterior[, at(effect), drop = FALSE], pull)
  variance <- posterior[, (k + 1L) * (effect - 1L) + 1L, drop = FALSE]

  uncertainty <- rep(1, genes)
  compared <- match(compared, colnames(naive)[-1L]) + 1L
  if (length(compared)) {
    later <- joint_means(fit, phi, split_design, estimate)$later / fit$s2.post
    assumed <- inverse_information(naive, later)
    a <- posterior[, at(compared), drop = FALSE]
    b <- assumed[, as.vector(outer(compared, p * (compared - 1L), `+`)),
      drop = FALSE]
    uncertainty <- largest_ratio(a, b, length(compared))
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

# How much wider than `prior` the spread of batch effects must be to explain each
# gene, so that genes that stand out are not pulled to the average. This is a
# Student t prior with 4 degrees of freedom: the scale has an inverse-gamma prior,
# cut off at 1, and the result is its posterior geometric mean.
tail_scale <- function(centred, covariance, prior) {
  q <- ncol(centred)
  log_scale <- seq(0, log(1e8), by = log(2) / 2)
  log_prior <- -2 * log_scale - 2 * exp(-log_scale)
  log_prior[1L] <- log_prior[1L] - log(2) # half a step at the cut-off
  # In units of the prior, one rotation per gene makes its effects independent
  # for every scale.
  whiten <- backsolve(chol(prior), diag(q), transpose = TRUE)
  noise <- gene_eigen(covariance %*% t(whiten %x% whiten), q)
  centred <- centred %*% t(whiten)
  effect <- vapply(seq_len(q), function(j) rowSums(centred *
    noise$vectors[, seq_len(q) + q * (j - 1L), drop = FALSE])^2,
    numeric(nrow(centred)))
  dim(effect) <- dim(centred)
  log_density <- vapply(seq_along(log_scale), function(s) {
    variance <- noise$values + exp(log_scale[s])
    log_prior[s] - 0.5 * rowSums(log(variance) + effect / variance)
  }, numeric(nrow(centred)))
  dim(log_density) <- c(nrow(centred), length(log_scale))
  weight <- exp(log_density - do.call(pmax, as.data.frame(log_density)))
  scale <- exp(as.vector(weight %*% log_scale) / rowSums(weight))
  ifelse(is.finite(scale), scale, 1)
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
