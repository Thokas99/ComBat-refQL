# Small cases with known answers, one for each rule of the method.

three_batches <- function() {
  set.seed(3)
  batch <- factor(rep(c("A", "B", "C"), each = 6L))
  group <- c(rep("x", 6), rep("y", 6), rep(c("x", "y"), 3))
  counts <- matrix(stats::rnbinom(300 * 18, mu = 200, size = 10), 300,
    dimnames = list(paste0("g", 1:300), paste0("s", 1:18)))
  list(batch = batch, counts = counts,
    model = combat_fit(combat_prepare(counts, batch, group, verbose = FALSE), "A",
      verbose = FALSE))
}

test_that("the spread of batch effects ignores noisy genes and outliers", {
  prior_variance <- function(delta, noise) batch_effect_prior(matrix(delta),
    matrix(noise, length(delta)))$covariance[1L]
  clear <- rep(c(-0.5, 0.5), 150)
  noisy <- rep(c(-1.5, 1.5), 50)
  expect_equal(prior_variance(c(clear, noisy), rep(c(0.01, 1), c(300, 100))),
    0.5^2 - 0.01)
  expect_equal(prior_variance(c(clear, -100, 100), 0.01), 0.5^2 - 0.01)
})

test_that("few degrees of freedom raise the uncertainty by df / (df - 2)", {
  z <- three_batches()
  uncertainty <- function(df) {
    fit <- z$model$fit
    fit$df.prior <- rep(0, 300)
    fit$df.residual <- rep(df, 300)
    shrink_batch_effects(fit, rep(0.1, 18), z$batch, "A", "groupy")$uncertainty
  }
  expect_equal(uncertainty(4) / uncertainty(1e12), rep(2, 300))
})

test_that("without shrinkage the uncertainty is the ratio of two textbook variances", {
  z <- three_batches()
  fit <- z$model$fit
  phi <- rep(0.1, 18)
  local_mocked_bindings(batch_effect_prior = function(delta, covariance) list(
    mean = c(0, 0), covariance = diag(Inf, 2), status = "insufficient_genes"))
  result <- shrink_batch_effects(fit, phi, z$batch, "A", "groupy")

  designs <- naive_design(fit$design, z$batch, c("B", "C"))
  full <- cbind(designs$naive, designs$source)
  weights <- working_weights(fit$fitted.values, phi) / fit$s2.post
  later <- joint_means(fit, phi, designs,
    matrix(result$contrasts$posterior_delta, 300))$later / fit$s2.post
  variance <- function(design, w) solve(crossprod(design * sqrt(w)))[2, 2]
  ratio <- vapply(1:300, function(g) variance(full, weights[g, ]) /
    variance(designs$naive, later[g, ]), 0)
  expect_equal(result$uncertainty,
    ratio / (1 - 2 / pmax(fit$df.prior + fit$df.residual, 3)))
})

test_that("the wanted spread accounts for the estimated batch effects", {
  z <- three_batches()
  seen <- NULL
  original <- spread_counts
  local_mocked_bindings(spread_counts = function(residual, weights, design, batch,
                                                 moved, wanted) {
    seen <<- list(residual = residual, wanted = wanted)
    original(residual, weights, design, batch, moved, wanted)
  })
  suppressWarnings(combat_adjust(z$model, verbose = FALSE))
  model <- z$model
  phi <- model$dispersion$dispersion[match(z$batch, model$dispersion$batch)]
  weights <- joint_means(model$fit, phi,
    naive_design(model$fit$design, z$batch, c("B", "C")),
    matrix(model$contrasts$posterior_delta, 300))$weights
  # 18 samples; 2 coefficients without batch and 2 batch effects
  expect_equal(seen$wanted, model$uncertainty *
    rowSums(weights * seen$residual^2) * (18 - 2) / (18 - 2 - 2),
    ignore_attr = TRUE)
})

test_that("the spread of the counts is raised step by step and within limits", {
  spread <- function(moved, wanted, reference = c(0, 0)) {
    n <- 2L + length(moved)
    spread_counts(matrix(c(reference, moved), 1L), matrix(1, 1L, n),
      matrix(1, n, 1L), factor(rep(c("A", "B"), c(2L, n - 2L))),
      seq_len(n) > 2L, wanted)
  }
  expect_equal(c(spread(c(0, 0), 0, reference = c(5, 5))$counts), c(0.2, 0.2))
  expect_equal(spread(c(-0.01, 0.01), 1)$factor, 10)
  expect_true(spread(c(-0.01, 0.01), 0.03)$short)
  # One step stops at 2; counts cut off at zero need more.
  expect_gt(spread(c(-0.8, 0, 0.3, 0.5), 3.9)$factor, 5)
})

test_that("wide and singular designs are inverted safely", {
  set.seed(1)
  wide <- matrix(stats::rnorm(40 * 16), 40)
  expect_equal(c(inverse_information(wide, matrix(1, 1, 40))),
    c(solve(crossprod(wide))))
  x <- stats::rnorm(8)
  singular <- cbind(1, x, 2 + 3 * x)
  expect_true(all(is.na(inverse_information(singular,
    matrix(stats::rexp(200 * 8), 200)))))
})

test_that("groups without counts keep a small weight and a finite mean", {
  expect_equal(c(working_weights(matrix(0), 0.1)), 1e-4)
  expect_equal(c(linear_predictor(list(fitted.values = matrix(0),
    offset = matrix(0)))), log(1e-4))
})

test_that("batch dispersions stay within limits", {
  dispersion <- function(score) batch_dispersion(data.frame(batch = c("A", "B"),
    reference_score = score, unexplained_biology = FALSE), "A")$dispersion
  expect_equal(dispersion(c(0.1, 10)), c(0.1, 4))
  expect_equal(dispersion(c(0, 0.1)), c(1e-4, 0.1))
})

test_that("reference scores ignore silent genes and compare with the runner-up", {
  set.seed(1)
  batch <- factor(rep(c("A", "B", "C"), each = 4L))
  counts <- matrix(stats::rnbinom(300 * 12, mu = 50,
    size = rep(c(2, 5, 20), each = 1200)), 300)
  select <- function(counts) select_reference(
    edgeR::DGEList(counts, lib.size = rep(1e4, 12)), batch)$batches
  batches <- select(counts)
  scores <- sort(batches$reference_score)
  expect_equal(batches$score_margin[1L], scores[2L] - scores[1L])
  expect_equal(select(rbind(counts, matrix(0, 3000, 12)))$reference_score,
    batches$reference_score)
})

test_that("the design compares groups and needs residual degrees of freedom", {
  design <- build_design(factor(rep(c("A", "B"), 4)),
    factor(rep(c("x", "x", "y", "y"), 2)), data.frame(age = 1:8))
  expect_identical(design$compared, "groupy")
  expect_error(build_design(factor(c("A", "B"))),
    class = "combatrefql_design_error")
})

test_that("invalid effects fail and a fifth of short genes is enough to warn", {
  z <- combatrefql_test_fixtures()[[1L]]
  model <- combat_fit(combat_prepare(z$counts, z$batch, z$group, verbose = FALSE), "1",
    verbose = FALSE)
  invalid <- model
  invalid$contrasts$valid[1L] <- FALSE
  expect_warning(fit <- combat_adjust(invalid, verbose = FALSE), "failed for 1 gene,")
  expect_identical(fit@gene_status$status[1L], "failed")

  original <- map_counts
  local_mocked_bindings(map_counts = function(...)
    utils::modifyList(original(...), list(overconfident = 0.2)))
  expect_warning(combat_adjust(model, verbose = FALSE), "For 20%")
})
