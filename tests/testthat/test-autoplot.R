test_that("autoplot dispatches for CombatRefQLFit", {
  z <- combatrefql_test_fixtures()[[1L]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, verbose = FALSE)

  overview <- ggplot2::autoplot(fit)
  expect_s3_class(overview, "patchwork")
  expect_s3_class(overview, "ggplot")

  if ("autoplot" %in% getNamespaceExports("ggplot2")) {
    expect_s3_class(ggplot2::autoplot(fit, type = "confidence"), "ggplot")
  }
})

test_that("individual diagnostic plots are regular ggplots", {
  z <- combatrefql_test_fixtures()[[1L]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, verbose = FALSE)
  types <- c("reference", "confidence", "shrinkage", "outcomes")

  plots <- lapply(types, function(type) ggplot2::autoplot(fit, type = type))
  names(plots) <- types
  for (plot in plots) expect_s3_class(plot, "ggplot")

  expect_s3_class(
    plots$confidence + ggplot2::labs(title = NULL),
    "ggplot"
  )
  expect_true(all(c("batch", "reference_score", "selected") %in%
    names(plots$reference$data)))
  expect_true(all(c("source_batch", "confidence_score") %in%
    names(plots$confidence$data)))
  expect_true(all(c("raw_delta", "posterior_delta", "source_batch") %in%
    names(plots$shrinkage$data)))
  expect_equal(as.character(plots$outcomes$data$outcome),
    c("adjusted", "unsupported", "failed"))
})

test_that("automatic and explicit references plot cleanly", {
  z <- combatrefql_test_fixtures()[[1L]]
  automatic <- combat_ref_ql(z$counts, z$batch, z$group, verbose = FALSE)
  explicit <- combat_ref_ql(z$counts, z$batch, z$group,
    reference = "1", verbose = FALSE)

  expect_true(all(is.finite(automatic@diagnostics$batches$reference_score)))
  expect_s3_class(ggplot2::autoplot(automatic, type = "reference"), "ggplot")
  expect_s3_class(ggplot2::autoplot(explicit, type = "reference"), "ggplot")
  expect_true(any(explicit@diagnostics$batches$selected))
})

test_that("plot data retain supported outcome categories and multiple facets", {
  z <- combatrefql_test_fixtures()[[1L]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, verbose = FALSE)
  outcomes <- ggplot2::autoplot(fit, type = "outcomes")
  confidence <- ggplot2::autoplot(fit, type = "confidence")
  shrinkage <- ggplot2::autoplot(fit, type = "shrinkage")

  expect_equal(as.character(outcomes$data$outcome),
    c("adjusted", "unsupported", "failed"))
  expect_true(all(outcomes$data$proportion >= 0 & outcomes$data$proportion <= 1))
  expect_equal(length(unique(as.character(confidence$data$source_batch))), 1L)
  expect_equal(length(unique(shrinkage$data$source_batch)), 1L)
  expect_true(all(c("adjusted", "unsupported", "failed") %in%
    as.character(outcomes$data$outcome)))
})

test_that("multiple source batches and low-information batches remain legible", {
  set.seed(21)
  counts <- matrix(stats::rnbinom(120 * 12, mu = 30, size = 8), nrow = 120,
    dimnames = list(paste0("gene", seq_len(120)), paste0("sample", seq_len(12))))
  batch <- rep(c("A", "B", "C"), each = 4L)
  group <- rep(rep(c("ctrl", "trt"), each = 2L), 3L)
  fit <- combat_ref_ql(counts, batch = batch, group = group,
    reference = "A", verbose = FALSE)
  shrinkage <- ggplot2::autoplot(fit, type = "shrinkage")
  expect_gte(length(unique(shrinkage$data$source_batch)), 2L)

  small_counts <- matrix(stats::rnbinom(60 * 7, mu = 30, size = 8), nrow = 60,
    dimnames = list(paste0("gene", seq_len(60)), paste0("sample", seq_len(7))))
  small_fit <- combat_ref_ql(small_counts,
    batch = c(rep("A", 6L), "B"), reference = "A", verbose = FALSE)
  expect_s3_class(ggplot2::autoplot(small_fit, type = "confidence"), "ggplot")
  expect_lte(max(small_fit@diagnostics$correction_confidence$confidence_score), 0.25)
})

test_that("invalid plot types fail clearly", {
  z <- combatrefql_test_fixtures()[[1L]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, verbose = FALSE)
  expect_error(ggplot2::autoplot(fit, type = "pca"),
    "should be one of")
})

test_that("autoplot does not mutate the fit", {
  z <- combatrefql_test_fixtures()[[1L]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, verbose = FALSE)
  counts <- fit@counts
  diagnostics <- fit@diagnostics

  ggplot2::autoplot(fit)

  expect_identical(fit@counts, counts)
  expect_identical(fit@diagnostics, diagnostics)
})
