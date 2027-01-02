# Idea: a flexible empirical Bayes prior for the batch effects.
#
# delta_g (all batch effects of gene g) ~ sum_k pi_k N(m_k(a_g), c_k T(a_g))
# raw_g | delta_g ~ N(delta_g, V_g) from the negative-binomial fit
#
# T(a), m(a): moment estimates, optionally within groups of gene abundance a.
# c_k: a grid of scales (ash / g-modelling); m_k = 0 for the "no batch effect"
# component, else m(a). pi_k: marginal likelihood, by EM (convex).
# The posterior mean goes into contrasts$posterior_delta and the posterior
# variance of the protected comparisons into `uncertainty`; the count mapping is
# the package's own.
prior_model <- function(model, mix = TRUE, bins = 1L, tail = FALSE,
                        pool_cov = FALSE) {
  ns <- asNamespace("combatrefql")
  fit <- model$fit
  batch <- model$prepared$batch
  sources <- setdiff(levels(batch), model$reference)
  design <- ns$naive_design(fit$design, batch, sources)
  full <- cbind(design$naive, design$source)
  p <- ncol(design$naive); q <- length(sources); k <- p + q
  effect <- p + seq_len(q); G <- nrow(fit$fitted.values)
  at <- function(i, j = i) as.vector(outer(i, k * (j - 1L), `+`))
  weights <- ns$working_weights(fit, model$dispersion$dispersion) / fit$s2.post
  information <- ns$gene_information(full, weights)
  raw <- ns$invert_information(information)
  linear <- log(pmax(fit$fitted.values, 1e-4)) -
    as.matrix(edgeR::expandAsMatrix(fit$offset, dim(fit$fitted.values)))
  coefficients <- ns$gene_product(raw, (weights * linear) %*% full)
  delta <- coefficients[, effect, drop = FALSE]
  V <- raw[, at(effect), drop = FALSE]

  abundance <- rank(edgeR::aveLogCPM(model$prepared$dge[model$prepared$keep, ]),
    ties.method = "first")
  group <- ceiling(bins * abundance / G)
  scales <- if (mix) c(0, 1/16, 1/4, 1, 4, 16, 64, 256) else 1
  null <- scales == 0
  mean <- matrix(0, G, q); cov <- vector("list", bins)
  for (b in seq_len(bins)) {
    prior <- ns$batch_effect_prior(delta[group == b, , drop = FALSE],
      V[group == b, , drop = FALSE])
    mean[group == b, ] <- rep(prior$mean, each = sum(group == b))
    cov[[b]] <- prior$covariance
  }
  if (pool_cov) cov[] <- list(ns$batch_effect_prior(delta - mean, V)$covariance)
  # The package's Student-t widening for genes that stand out (scale >= 1).
  longer <- rep(1, G)
  if (tail) for (b in seq_len(bins)) longer[group == b] <- ns$tail_scale(
    (delta - mean)[group == b, , drop = FALSE], V[group == b, , drop = FALSE],
    cov[[b]])
  scales[null] <- 1e-3

  # Marginal log density of every gene under every component.
  logdens <- matrix(0, G, length(scales))
  for (g in seq_len(G)) {
    v <- matrix(V[g, ], q); T <- cov[[group[g]]]
    for (s in seq_along(scales)) {
      R <- chol(v + scales[s] * T)
      z <- backsolve(R, delta[g, ] - if (null[s]) 0 else mean[g, ], transpose = TRUE)
      logdens[g, s] <- -sum(log(diag(R))) - 0.5 * sum(z^2)
    }
  }
  dens <- exp(logdens - apply(logdens, 1L, max))
  dens[!is.finite(dens)] <- 0
  pi <- rep(1 / length(scales), length(scales))
  for (step in seq_len(200L)) {
    r <- dens * rep(pi, each = G)
    r <- r / pmax(rowSums(r), 1e-300)
    new <- colMeans(r)
    done <- max(abs(new - pi)) < 1e-4
    pi <- new
    if (done) break
  }

  # Posterior mean and covariance of all coefficients, over the components.
  first <- matrix(0, G, k); second <- matrix(0, G, k * k)
  for (s in seq_along(scales)) {
    precision <- matrix(0, G, q * q)
    for (b in seq_len(bins)) precision[group == b, ] <-
      rep(solve(scales[s] * cov[[b]]), each = sum(group == b))
    precision <- precision / longer
    posterior <- information
    posterior[, at(effect)] <- posterior[, at(effect)] + precision
    posterior <- ns$invert_information(posterior)
    centre <- if (null[s]) matrix(0, G, q) else mean
    shift <- matrix(0, G, k)
    shift[, effect] <- ns$gene_product(precision, centre - delta)
    estimate <- coefficients + ns$gene_product(posterior, shift)
    first <- first + r[, s] * estimate
    second <- second + r[, s] * (posterior +
      estimate[, rep(seq_len(k), k)] * estimate[, rep(seq_len(k), each = k)])
  }
  covariance <- second - first[, rep(seq_len(k), k)] * first[, rep(seq_len(k), each = k)]

  compared <- match(model$prepared$design$compared, colnames(design$naive)[-1L]) + 1L
  assumed <- ns$inverse_information(design$naive, weights)
  uncertainty <- ns$largest_ratio(covariance[, at(compared), drop = FALSE],
    assumed[, as.vector(outer(compared, p * (compared - 1L), `+`)), drop = FALSE],
    length(compared))
  uncertainty[!is.finite(uncertainty)] <- 1
  estimate <- first[, effect, drop = FALSE]
  estimate[!is.finite(estimate)] <- 0
  model$contrasts$posterior_delta <- as.vector(estimate)
  model$uncertainty <- uncertainty
  model$prior_weights <- pi
  model
}
