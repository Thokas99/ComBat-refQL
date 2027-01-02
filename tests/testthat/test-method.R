test_that("batch contrasts do not depend on factor level order", {
  z <- combatrefql_test_fixtures()[[2]]
  a <- combat_ref_ql(z$counts, factor(z$batch, c("batch_A", "batch_B")),
    z$group, reference = "batch_A", verbose = FALSE)
  b <- combat_ref_ql(z$counts, factor(z$batch, c("batch_B", "batch_A")),
    z$group, reference = "batch_A", verbose = FALSE)
  da <- a@diagnostics$batch_contrasts[order(a@diagnostics$batch_contrasts$gene), ]
  db <- b@diagnostics$batch_contrasts[order(b@diagnostics$batch_contrasts$gene), ]
  expect_equal(da$raw_delta, db$raw_delta, tolerance = 1e-8)
  expect_equal(da$ql_variance, db$ql_variance, tolerance = 1e-8)
})

test_that("QL contrast covariance agrees with the edgeR one-df test", {
  set.seed(42)
  genes <- 200L
  batch <- factor(rep(c("A", "B"), each = 6))
  group <- factor(rep(rep(c("C", "T"), each = 3), 2))
  design <- stats::model.matrix(~ 0 + batch + group)
  means <- outer(stats::runif(genes, 30, 200),
    exp(c(rep(0, 6), rep(0.15, 6))))
  counts <- matrix(stats::rnbinom(genes * 12, mu = means, size = 10), genes,
    dimnames = list(paste0("g", seq_len(genes)), NULL))
  dge <- edgeR::DGEList(counts)
  dge <- edgeR::normLibSizes(dge, method = "TMMwsp")
  fit <- combatrefql:::fit_ql_model(dge, design, matrix(0.1, genes, 12))
  contrast <- c(-1, 1, 0)
  covariance <- combatrefql:::shrink_batch_effects(fit, rep(0.1, 12), batch, "A",
    character())$contrasts
  qlf <- edgeR::glmQLFTest(fit, contrast = contrast)$table$F
  wald <- covariance$raw_delta^2 / covariance$ql_variance

  expect_gt(stats::cor(qlf, wald), 0.999)
  expect_lt(stats::quantile(abs(qlf - wald) / pmax(qlf, 1e-8), 0.9), 0.03)
})

test_that("the public API exposes one integrated statistical method", {
  z <- combatrefql_test_fixtures()[[1]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, reference = "1",
    verbose = FALSE)
  expect_identical(names(formals(combat_ref_ql)), c("counts", "batch", "group",
    "covariates", "reference", "fractional_counts", "verbose", "nthreads"))
  expect_identical(fit@specification$method,
    "ComBat-refQL integrated reference-batch adjustment")
  expect_identical(fit@counts[, z$batch == 1], z$counts[, z$batch == 1])
})

test_that("nthreads is validated and does not change results", {
  z <- combatrefql_test_fixtures()[[1]]
  # Automatic reference selection, so that all three QL fits get the argument.
  one <- combat_ref_ql(z$counts, z$batch, z$group, verbose = FALSE)
  two <- combat_ref_ql(z$counts, z$batch, z$group, verbose = FALSE,
    nthreads = 2)
  expect_identical(two@counts, one@counts)
  expect_identical(two@model, one@model)
  for (value in list(0, -1, 1.5, NA, Inf, c(1, 2), "2", TRUE, NULL, 3e9)) {
    expect_error(
      combat_ref_ql(z$counts, z$batch, z$group, verbose = FALSE,
        nthreads = value),
      class = "combatrefql_input_error", regexp = "nthreads")
  }
})

test_that("batched information inverses equal per-gene solve()", {
  set.seed(7)
  design <- stats::model.matrix(~ 0 + factor(rep(1:3, each = 4)) +
    factor(rep(1:2, 6)) + stats::rnorm(12))
  w <- matrix(stats::rexp(50 * 12), 50)
  w[1, 1:4] <- 1e-9                # badly scaled: handled by solve()
  w[2, 1:4] <- 0                   # singular
  w[3, 1] <- NaN
  expected <- t(apply(w, 1, function(x) tryCatch(
    as.vector(solve(crossprod(design * sqrt(x)))),
    error = function(error) rep(NA_real_, ncol(design)^2))))
  expect_equal(combatrefql:::inverse_information(design, w), expected,
    tolerance = 1e-10, ignore_attr = TRUE)
  expect_true(all(is.na(expected[2, ])) && all(is.finite(expected[1, ])))
})

test_that("matrices of all genes are decomposed like one at a time", {
  set.seed(8)
  for (q in 1:4) {
    random <- function() t(replicate(20, as.vector(crossprod(matrix(
      stats::rnorm(q * (q + 2)), q + 2)))))
    a <- matrix(random(), 20)
    b <- matrix(random(), 20)
    found <- combatrefql:::gene_eigen(a, q)
    expected <- t(apply(a, 1, function(x) eigen(matrix(x, q))$values))
    expect_equal(matrix(t(apply(found$values, 1, sort, decreasing = TRUE)), 20),
      matrix(expected, 20))
    vectors <- matrix(found$vectors[1, ], q)
    expect_equal(vectors %*% diag(found$values[1, ], q) %*% t(vectors),
      matrix(a[1, ], q))
    expect_equal(combatrefql:::largest_ratio(a, b, q), vapply(1:20, function(g)
      max(Re(eigen(solve(matrix(b[g, ], q), matrix(a[g, ], q)))$values)),
      numeric(1)))
  }
  a[1, 1] <- NA
  expect_true(is.na(combatrefql:::largest_ratio(a, b, 4)[1]))
  expect_true(all(is.finite(combatrefql:::largest_ratio(a, b, 4)[-1])))
})

test_that("batch dispersion multipliers and effects recover a simulated truth", {
  set.seed(21)
  genes <- 1500L
  batch <- factor(rep(c("A", "B"), each = 8))
  group <- rep(c("x", "y"), 8)
  effect <- stats::rnorm(genes, 0, 0.6)
  mu <- stats::rlnorm(genes, 5, 1) * exp(outer(effect, batch == "B"))
  phi <- rep(ifelse(batch == "B", 0.1, 0.05), each = genes)
  counts <- matrix(stats::rnbinom(length(mu), mu = mu, size = 1 / phi), genes,
    dimnames = list(paste0("g", seq_len(genes)), paste0("s", 1:16)))
  fit <- combat_ref_ql(counts, batch, group, reference = "A", verbose = FALSE)
  expect_equal(fit@diagnostics$dispersion$multiplier[2], 2,
    tolerance = 0.15)
  contrasts <- fit@diagnostics$batch_contrasts
  expect_gt(stats::cor(contrasts$posterior_delta, effect), 0.95)
})

test_that("batches that cannot be scored borrow a dispersion", {
  batches <- data.frame(batch = c("A", "B", "C"),
    reference_score = c(0.1, Inf, 0.3), unexplained_biology = FALSE)
  found <- combatrefql:::batch_dispersion(batches, "A")
  expect_equal(found$dispersion, c(0.1, 0.2, 0.3))
  expect_equal(found$multiplier, c(1, 2, 3))
  expect_identical(found$status, c("estimated", "borrowed", "estimated"))
})

test_that("edgeR gives the fit that the method was validated with", {
  # Stored from edgeR 5.0.1. If an update of edgeR changes them, run the benchmark
  # in validation/ again before storing new ones.
  set.seed(6)
  batch <- rep(c("A", "B"), each = 6)
  counts <- matrix(stats::rnbinom(400 * 12, mu = 200,
    size = rep(c(2, 5, 20, 50), 100)), 400,
    dimnames = list(paste0("g", 1:400), paste0("s", 1:12)))
  counts[1:100, batch == "B"] <- 2 * counts[1:100, batch == "B"]
  model <- combat_fit(combat_prepare(counts, batch, rep(c("x", "y"), 6),
    verbose = FALSE), "A", verbose = FALSE)
  genes <- c(1, 50, 200, 400)
  expect_equal(unname(model$fit$s2.post[genes]),
    c(1.458916, 0.5288101, 0.1284227, 0.2148747), tolerance = 1e-4)
  expect_equal(model$contrasts$raw_delta[genes],
    c(0.8553868, 0.1482123, -0.2288596, -0.2456208), tolerance = 1e-4)
})
