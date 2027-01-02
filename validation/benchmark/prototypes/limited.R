# Idea: limited-translation empirical Bayes (Efron and Morris), limited by what
# matters. A Gaussian prior (delta_G) keeps low-count genes far better than the
# package's Student-t widening (delta_t), but its bias leaks into the group
# comparison when batch and group are entangled. The leak of a residual batch
# effect r into the protected coefficients is H r, with
#   H = (X'WX)^-1 X'WZ   (X: design without batch, Z: batch indicators).
# So move from delta_t toward delta_G only as far as the leak stays below
# `limit` standard errors of every protected coefficient:
#   delta = delta_t + s (delta_G - delta_t), s = min(1, limit / max_j |H d|_j / se_j)
# The uncertainty used for widening stays that of delta_t. With a balanced design
# H = 0 and delta = delta_G.
limited_model <- function(model, limit, target = function(m)
    prior_model(m, mix = FALSE)) {
  ns <- asNamespace("combatrefql")
  fit <- model$fit
  batch <- model$prepared$batch
  sources <- setdiff(levels(batch), model$reference)
  design <- ns$naive_design(fit$design, batch, sources)
  p <- ncol(design$naive); q <- length(sources); k <- p + q
  G <- nrow(fit$fitted.values)
  weights <- ns$working_weights(fit, model$dispersion$dispersion) / fit$s2.post
  information <- ns$gene_information(cbind(design$naive, design$source), weights)
  assumed <- ns$inverse_information(design$naive, weights)
  gauss <- target(model)$contrasts$posterior_delta
  d <- matrix(gauss - model$contrasts$posterior_delta, G)
  cross <- vapply(seq_len(p), function(i)
    rowSums(information[, i + k * (p + seq_len(q) - 1L), drop = FALSE] * d),
    numeric(G))
  leak <- ns$gene_product(assumed, cross)
  compared <- match(model$prepared$design$compared, colnames(design$naive)[-1L]) + 1L
  worst <- 0
  for (j in compared)
    worst <- pmax(worst, abs(leak[, j]) / sqrt(assumed[, j + p * (j - 1L)]))
  s <- pmin(1, limit / pmax(worst, 1e-12))
  s[!is.finite(s)] <- 0
  model$contrasts$posterior_delta <- model$contrasts$posterior_delta +
    rep(s, q) * as.vector(d)
  model
}

# The same limit on the count floor of floor.R, which only touches genes that the
# correction would otherwise erase.
limited_floor <- function(model, floor, limit)
  limited_model(model, limit, function(m) floor_model(m, floor))
