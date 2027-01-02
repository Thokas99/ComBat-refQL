test_that("autoplot dispatches for CombatRefQLFit", {
  z <- combatrefql_test_fixtures()[[1L]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, verbose = FALSE)

  overview <- ggplot2::autoplot(fit)
  expect_s3_class(overview, "patchwork")
  expect_s3_class(overview, "ggplot")

  expect_s3_class(ggplot2::autoplot(fit, type = "samples"), "ggplot")
})

test_that("individual diagnostic plots are regular ggplots", {
  z <- combatrefql_test_fixtures()[[1L]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, verbose = FALSE)
  for (type in c("samples", "corrections", "reference")) {
    plot <- ggplot2::autoplot(fit, type = type)
    expect_s3_class(plot + ggplot2::labs(title = NULL), "ggplot")
    expect_no_warning(ggplot2::ggplot_build(plot))
  }
  corrections <- ggplot2::autoplot(fit, type = "corrections")
  expect_equal(nrow(corrections$data), sum(fit@gene_status$status == "adjusted"))
  expect_match(corrections$labels$caption, "2 genes kept their original counts")
})

test_that("the sample plot shows whether batch or group dominates", {
  set.seed(5)
  batch <- rep(c("A", "B"), each = 6L)
  group <- rep(c("x", "y"), 6L)
  mu <- exp(3 + outer(stats::rnorm(300), batch == "B") +
    outer(stats::rnorm(300, sd = 0.5), group == "y"))
  counts <- matrix(stats::rnbinom(length(mu), mu = mu, size = 10), 300,
    dimnames = list(paste0("g", 1:300), paste0("s", 1:12)))
  fit <- combat_ref_ql(counts, batch, group, verbose = FALSE)
  pca <- fit@diagnostics$pca
  before <- pca[pca$stage == "Before", ][1L, ]
  after <- pca[pca$stage == "After", ][1L, ]
  expect_identical(pca$sample, rep(colnames(counts), 2L))
  expect_gt(before$batch_share, 0.4)
  expect_lt(after$batch_share, 0.1)
  # Both stages are on the scale of the variation before: the group keeps its share.
  expect_equal(after$group_share, before$group_share, tolerance = 0.1)

  # Genes that cannot be adjusted do not change what is shown about the others.
  empty <- rbind(counts, matrix(rep(c(0L, 5000L), each = 6L), 5L, 12L, byrow = TRUE,
    dimnames = list(paste0("z", 1:5), colnames(counts))))
  fit <- combat_ref_ql(empty, batch, group, verbose = FALSE)
  expect_equal(sum(fit@gene_status$status == "unsupported"), 5L)
  pca <- fit@diagnostics$pca
  expect_lt(pca$batch_share[pca$stage == "After"][1L], 0.1)
  one <- sample_pca(counts[1:3, ], counts[1:3, ], batch, group, c(TRUE, FALSE, FALSE))
  expect_true(all(one$PC2 == 0))

  alone <- combat_ref_ql(counts, batch, verbose = FALSE)
  expect_true(all(is.na(alone@diagnostics$pca$group_share)))
  expect_no_warning(ggplot2::ggplot_build(
    ggplot2::autoplot(alone, type = "samples")))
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
  colours <- batch_colours(explicit@diagnostics$batches)
  expect_identical(names(colours)[colours == plot_blue], "1")
  expect_length(unique(colours), nrow(explicit@diagnostics$batches))
})

test_that("multiple source batches and low-information batches remain legible", {
  set.seed(21)
  counts <- matrix(stats::rnbinom(120 * 12, mu = 30, size = 8), nrow = 120,
    dimnames = list(paste0("gene", seq_len(120)), paste0("sample", seq_len(12))))
  batch <- rep(c("A", "B", "C"), each = 4L)
  group <- rep(rep(c("ctrl", "trt"), each = 2L), 3L)
  fit <- combat_ref_ql(counts, batch = batch, group = group,
    reference = "A", verbose = FALSE)
  corrections <- ggplot2::autoplot(fit, type = "corrections")
  expect_equal(nlevels(corrections$data$panel), 2L)

  small_counts <- matrix(stats::rnbinom(60 * 7, mu = 30, size = 8), nrow = 60,
    dimnames = list(paste0("gene", seq_len(60)), paste0("sample", seq_len(7))))
  small_fit <- combat_ref_ql(small_counts,
    batch = c(rep("A", 6L), "B"), reference = "A", verbose = FALSE)
  expect_no_warning(ggplot2::ggplot_build(
    ggplot2::autoplot(small_fit, type = "corrections")))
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

test_that("a result without any adjusted gene gives a clear message", {
  z <- combatrefql_test_fixtures()[[1L]]
  model <- combat_fit(combat_prepare(z$counts, z$batch, z$group, verbose = FALSE), "1",
    verbose = FALSE)
  model$contrasts$posterior_delta[] <- NA_real_
  expect_warning(fit <- combat_adjust(model, verbose = FALSE), "failed for 4 genes")
  expect_error(ggplot2::autoplot(fit, type = "corrections"), "No gene was adjusted",
    class = "combatrefql_input_error")
})
