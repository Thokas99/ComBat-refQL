# Idea: transport each source count to the reference batch's negative-binomial
# spread before mapping (a mid-probability quantile map, in the manner of optimal
# transport on the line), then let the package shift the mean and widen.
#   y' = Qnb(P(Y < y) + P(Y = y) / 2; mu, phi_reference), Y ~ NB(mu, phi_batch)
transport_model <- function(model) {
  counts <- model$prepared$counts
  genes <- which(model$prepared$keep)
  batch <- model$prepared$batch
  mu <- pmax(model$fit$fitted.values, 1e-4)
  phi <- model$dispersion$dispersion
  reference <- model$dispersion$reference
  for (j in which(batch != model$reference)) {
    y <- counts[genes, j]
    p <- stats::pnbinom(y - 1, mu = mu[, j], size = 1 / phi[, j]) +
      stats::dnbinom(y, mu = mu[, j], size = 1 / phi[, j]) / 2
    moved <- stats::qnbinom(pmin(p, 1 - 1e-12), mu = mu[, j], size = 1 / reference)
    counts[genes, j] <- ifelse(is.finite(moved), moved, y)
  }
  model$prepared$counts <- counts
  model
}
