simulate_effects <- function(effect, batch, group = NULL, mean = 200, size = 20,
                             signal = 0) {
  genes <- nrow(effect)
  sources <- stats::model.matrix(~ batch)[, -1, drop = FALSE]
  mu <- mean * exp(effect %*% t(sources) +
    if (is.null(group)) 0 else outer(rep_len(signal, genes), group == "y"))
  matrix(stats::rnbinom(length(mu), mu = mu, size = size), genes,
    dimnames = list(paste0("g", seq_len(genes)), paste0("s", seq_along(batch))))
}

test_that("the prior recovers the spread of the batch effects", {
  set.seed(1)
  truth <- cbind(stats::rnorm(5000, 1, 0.5), 0)
  truth[, 2] <- -1 + 0.8 * (truth[, 1] - 1) + stats::rnorm(5000, 0, 0.3)
  noise <- 0.04
  delta <- truth + stats::rnorm(10000, 0, sqrt(noise))
  covariance <- matrix(c(noise, 0, 0, noise), 5000, 4, byrow = TRUE)
  prior <- combatrefql:::batch_effect_prior(delta, covariance)
  expect_equal(prior$mean, c(1, -1), tolerance = 0.05)
  expect_equal(prior$covariance, stats::cov(truth), tolerance = 0.1)
  expect_identical(prior$status, "estimated")

  same <- combatrefql:::batch_effect_prior(matrix(1, 5, 1), matrix(0.1, 5, 1))
  expect_identical(same$status, "zero_prior_variance")
  expect_lte(same$covariance[1], 1e-6)
  one <- combatrefql:::batch_effect_prior(matrix(c(1, NA), 2), matrix(c(1, NA), 2))
  expect_identical(one$status, "insufficient_genes")
})

test_that("the prior width equals its integral", {
  exact <- function(effect, noise) {
    density <- function(s) exp(-2 * s - 2 * exp(-s)) *
      stats::dnorm(effect, 0, sqrt(exp(s) + noise))
    integral <- function(f) stats::integrate(f, 0, 25, rel.tol = 1e-8)$value
    exp(integral(function(s) s * density(s)) / integral(density))
  }
  for (case in list(c(0, 1), c(0, 0.01), c(3, 1), c(10, 0.5)))
    expect_equal(combatrefql:::tail_scale(matrix(case[1]), matrix(case[2]),
      matrix(1)), exact(case[1], case[2]), tolerance = 0.03)
})

test_that("weak batch effects are shrunk, strong and unusual ones are kept", {
  set.seed(2)
  batch <- factor(rep(c("A", "B"), each = 4))
  error <- function(truth) {
    model <- combat_fit(combat_prepare(simulate_effects(truth, batch), batch), "A")
    shift <- function(x) x - truth[, 1] - stats::median(x - truth[, 1])
    c(raw = sqrt(mean(shift(model$contrasts$raw_delta)^2)),
      shrunken = sqrt(mean(shift(model$contrasts$posterior_delta)^2)),
      outlier = abs(shift(model$contrasts$posterior_delta)[1]))
  }
  none <- error(cbind(c(3, numeric(999))))
  expect_lt(none["shrunken"] / none["raw"], 0.5)
  expect_lt(none["outlier"], 0.5)
  strong <- error(cbind(stats::rnorm(1000, 0, 1.5)))
  expect_lt(strong["shrunken"] / strong["raw"], 1.05)
})

test_that("uncertainty is one when batch and group are balanced", {
  set.seed(3)
  batch <- factor(rep(c("A", "B", "C"), each = 6))
  balanced <- rep(c("x", "y"), 9)
  tangled <- c(rep("x", 6), rep("y", 6), rep(c("x", "y"), 3))
  uncertainty <- function(group) combat_fit(combat_prepare(simulate_effects(
    matrix(stats::rnorm(600, 0, 0.5), 300), batch), batch, group),
    "A")$uncertainty
  expect_equal(uncertainty(balanced), rep(1, 300), tolerance = 0.02)
  expect_gt(stats::median(uncertainty(tangled)), 1.5)
})

test_that("the coding of groups does not change the result", {
  set.seed(4)
  batch <- factor(rep(c("A", "B"), each = 9))
  group <- rep(c("x", "y", "z", "x", "x", "y", "z", "y", "x"), 2)
  counts <- simulate_effects(matrix(stats::rnorm(200, 0, 0.5)), batch)
  fit <- function(levels) combat_fit(combat_prepare(counts, batch,
    factor(group, levels)), "A")
  one <- fit(c("x", "y", "z"))
  two <- fit(c("z", "x", "y"))
  expect_equal(one$uncertainty, two$uncertainty, tolerance = 1e-5)
  expect_equal(one$contrasts$posterior_delta, two$contrasts$posterior_delta,
    tolerance = 1e-5)
})
