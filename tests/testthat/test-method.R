test_that("adaptive EB responds to QL uncertainty and boundary pooling", {
  precise <- combatrefql:::fit_adaptive_eb(c(-1, 0, 1), rep(1e-10, 3))
  noisy <- combatrefql:::fit_adaptive_eb(c(-1, 0, 1), rep(1e6, 3))
  pooled <- combatrefql:::fit_adaptive_eb(c(2, 2, 2), c(0.1, 0.2, 0.3))

  expect_equal(precise$posterior, c(-1, 0, 1), tolerance = 1e-5)
  expect_equal(noisy$posterior, rep(noisy$mean, 3), tolerance = 1e-5)
  expect_identical(pooled$variance, 0)
  expect_equal(pooled$posterior, rep(pooled$mean, 3))
})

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

test_that("batch contrasts are invariant to equivalent full-rank designs", {
  set.seed(101)
  batch <- factor(rep(c("A", "B"), each = 6))
  group <- factor(rep(rep(c("C", "T"), each = 3), 2))
  counts <- matrix(stats::rnbinom(120 * 12, mu = 40, size = 8), 120)
  dge <- edgeR::normLibSizes(edgeR::DGEList(counts), method = "TMMwsp")
  designs <- list(stats::model.matrix(~ batch + group),
    stats::model.matrix(~ 0 + batch + group))
  estimates <- lapply(designs, function(design) {
    fitted <- combatrefql:::fit_ql_model(dge, design)
    combatrefql:::contrast_covariance(fitted, fitted$dispersion, "B", "A")
  })
  expect_equal(estimates[[1]]$raw_delta, estimates[[2]]$raw_delta,
    tolerance = 1e-8)
  expect_equal(estimates[[1]]$ql_variance, estimates[[2]]$ql_variance,
    tolerance = 1e-8)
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
  dge <- edgeR::estimateDisp(dge, design)
  fit <- combatrefql:::fit_ql_model(dge, design)
  contrast <- combatrefql:::batch_contrast(design, "B", "A")
  covariance <- combatrefql:::contrast_covariance(fit, fit$dispersion, "B", "A")
  qlf <- edgeR::glmQLFTest(fit, contrast = contrast)$table$F
  wald <- covariance$raw_delta^2 / covariance$ql_variance

  expect_gt(stats::cor(qlf, wald), 0.999)
  expect_lt(stats::quantile(abs(qlf - wald) / pmax(qlf, 1e-8), 0.9), 0.03)
})

test_that("batch dispersion is reference-centred and information weighted", {
  z <- combatrefql_test_fixtures()[[1]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, reference = "1",
    verbose = FALSE)
  dispersion <- fit@diagnostics$dispersion
  by_batch <- dispersion[!duplicated(dispersion$batch), ]

  expect_identical(by_batch$d_batch[by_batch$batch == "1"], 0)
  expect_equal(dispersion$source_dispersion / dispersion$reference_dispersion,
    exp(dispersion$d_batch), tolerance = 1e-12)
  expect_true(all(dispersion$weighted_residual_information >= 0))
  expect_true(all(dispersion$precision_weight >= 0))
})

test_that("effective information has the required residual total and saturation", {
  batch <- factor(c("A", "A", "B", "B"))
  design <- stats::model.matrix(~ 0 + batch)
  fitted <- matrix(c(10, 20, 30, 40), 1)
  info <- combatrefql:::effective_residual_information(design, batch, fitted,
    matrix(0.1, 1, 4))
  expect_equal(sum(info$design_only$design_residual_information),
    nrow(design) - qr(design)$rank, tolerance = 1e-12)
  expect_equal(sum(info$weighted[1, ]), nrow(design) - qr(design)$rank,
    tolerance = 1e-10)
  expect_gt(info$precision[1, "B"], 0)

  saturated <- combatrefql:::effective_residual_information(diag(4), batch,
    fitted, matrix(0.1, 1, 4))
  expect_equal(saturated$weighted, matrix(0, 1, 2,
    dimnames = list(NULL, c("A", "B"))))
  expect_equal(saturated$precision, matrix(0, 1, 2,
    dimnames = list(NULL, c("A", "B"))))
  expect_lt(1 / trigamma(0.5), 1 / trigamma(2))
  residual_information <- c(0, 0.1, 0.5, 1, 2, 5)
  precision <- ifelse(residual_information == 0, 0,
    1 / trigamma(residual_information / 2))
  expect_true(all(diff(precision) > 0))
})

test_that("zero batch information has explicit source and reference behavior", {
  z <- combatrefql_test_fixtures()[[1]]
  prepared <- combatrefql:::prepare_inputs(z$counts, z$batch, z$group, NULL,
    "1", "round")
  dge <- combatrefql:::normalize_counts(prepared, "TMMwsp")
  keep <- combatrefql:::assess_support(prepared$counts, prepared$batch)
  dge <- dge[keep, , keep.lib.sizes = TRUE]
  design <- combatrefql:::build_design(prepared$batch, prepared$group)$matrix
  baseline <- combatrefql:::estimate_gene_dispersion(dge, design)
  fitted <- combatrefql:::fit_ql_model(dge, design,
    moderate = FALSE)$fitted.values
  information <- combatrefql:::effective_residual_information(design,
    prepared$batch, fitted, matrix(baseline, nrow(dge), ncol(dge)))

  source_zero <- information
  source_zero$precision[, "2"] <- 0
  estimated <- combatrefql:::estimate_batch_dispersion(dge,
    prepared$batch, "1", baseline, fitted, source_zero)
  expect_identical(unname(estimated$shifts["2"]), 0)
  expect_true(all(estimated$diagnostics$status[estimated$diagnostics$batch == "2"] ==
    "not_estimable"))

  reference_zero <- information
  reference_zero$precision[, "1"] <- 0
  expect_error(combatrefql:::estimate_batch_dispersion(dge,
    prepared$batch, "1", baseline, fitted, reference_zero),
    class = "combatrefql_statistical_error")
})

test_that("mid-P zero rule and distinct dispersions are explicit", {
  y <- matrix(0, 1, 1)
  mu <- matrix(4, 1, 1)
  phi <- matrix(0.2, 1, 1)
  expected <- 0.5 * stats::dnbinom(0, mu = 4, size = 5)
  mapped <- combatrefql:::midp_transport(y, mu, mu, phi, phi)
  expect_equal(mapped$probability, matrix(expected, 1, 1))

  support <- matrix(0:100, 1)
  equal <- combatrefql:::midp_transport(support, matrix(20, 1, 101),
    matrix(20, 1, 101), matrix(0.2, 1, 101), matrix(0.2, 1, 101))
  changed <- combatrefql:::midp_transport(support, matrix(20, 1, 101),
    matrix(20, 1, 101), matrix(0.5, 1, 101), matrix(0.05, 1, 101))
  expect_identical(equal$counts, support * 1)
  expect_false(identical(changed$counts, equal$counts))
})

test_that("the public API exposes one integrated statistical method", {
  z <- combatrefql_test_fixtures()[[1]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, reference = "1",
    verbose = FALSE)
  expect_identical(names(formals(combat_ref_ql)), c("counts", "batch", "group",
    "covariates", "reference", "fractional_counts", "chunk_size", "verbose",
    "nthreads"))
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
  # Chunks of one gene give the same rows as one large chunk.
  expect_identical(combatrefql:::by_gene_chunk(50, 5e6, function(g) w[g, ]), w)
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
  expect_equal(unname(fit@model$batch_dispersion_multipliers["B"]), 2,
    tolerance = 0.15)
  contrasts <- fit@diagnostics$batch_contrasts
  expect_gt(stats::cor(contrasts$posterior_delta, effect), 0.95)
})

test_that("a batch multiplier at the search limit is flagged", {
  counts <- matrix(rep(c(1, 400, 30, 900), 50 * 4), 50, 16, byrow = TRUE,
    dimnames = list(paste0("g", 1:50), paste0("s", 1:16)))
  batch <- factor(rep(c("A", "B"), each = 8))
  baseline <- rep(1e-3, 50)
  fitted <- matrix(mean(counts), 50, 16)
  information <- combatrefql:::effective_residual_information(
    stats::model.matrix(~ 0 + batch), batch, fitted, 1e-3)
  estimated <- combatrefql:::estimate_batch_dispersion(edgeR::DGEList(counts),
    batch, "A", baseline, fitted, information)
  expect_true(all(estimated$diagnostics$status == "at_search_limit"))
  expect_false(any(estimated$diagnostics$converged))
})
