test_that("startup banner is versioned and suppressible", {
  attach <- getFromNamespace(".onAttach", "combatrefql")
  version <- as.character(utils::packageVersion("combatrefql"))
  expect_message(attach(.libPaths()[1L], "combatrefql"),
    paste0("ComBat-refQL ", version), fixed = TRUE)
  expect_silent(suppressPackageStartupMessages(
    attach(.libPaths()[1L], "combatrefql")))
})

test_that("fitting output reports only the major stages", {
  z <- combatrefql_test_fixtures()[[1L]]
  fractional <- z$counts
  fractional[1L, 1L] <- fractional[1L, 1L] + 0.25
  output <- paste(capture.output(
    fit <- combat_ref_ql(fractional, z$batch, z$group, reference = "1"),
    type = "message"), collapse = "\n")

  expect_match(output, "Rounded 1 fractional values across 1 genes")
  expect_match(output, "Prepared 6 genes × 8 samples")
  expect_match(output, "Reference: 1")
  expect_match(output, "Model fitted")
  expect_match(output, "Adjusted 4 | Unchanged 2 | Failed 0", fixed = TRUE)
  expect_match(output, "Runtime: [0-9.]+ s")
  expect_false(any(grepl("Fitted preliminary model|Fitted final model|hierarchical batch-specific NB dispersion|Scored reference candidate|Mapped batch|edgeR|Model-fitting pipeline|preparation:|normalization:", output)))
  expect_silent(combat_ref_ql(z$counts, z$batch, z$group, reference = "1",
    verbose = FALSE))
})

test_that("fit printing is compact and summary retains diagnostics", {
  z <- combatrefql_test_fixtures()[[1L]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, reference = "1",
    verbose = FALSE)
  printed <- paste(capture.output(print(fit), type = "message"), collapse = "\n")
  expect_match(printed, "6 genes × 8 samples")
  expect_match(printed, "2 batches")
  expect_match(printed, "Biological groups 2")
  expect_match(printed, "Reference")
  expect_match(printed, "Outcome")
  expect_match(printed, "Confidence")
  expect_match(printed, "Runtime")
  expect_false(any(grepl("Normalization|TMMwsp|Transport|Evidence-adaptive EB|Hierarchical NB", printed)))
  expect_match(printed, "Adjusted +4 \\(66.7%\\)")
  expect_match(printed, "Unchanged +2 \\(33.3%\\)")
  expect_match(printed, "Failed +0")
  expect_match(printed, "[0-9.]+ s")

  diagnostic <- summary(fit)
  expect_true(all(c("samples", "coefficients", "rank", "residual_df",
    "condition_number") %in% names(diagnostic@design)))
  expect_true(all(c("reference_score", "second_best", "score_margin") %in%
    names(diagnostic@batches)))
  expect_true(all(c("multiplier", "status") %in% names(diagnostic@dispersion)))
  expect_true(all(c("median_weight", "status") %in% names(diagnostic@shrinkage)))
  expect_true(all(c("high", "moderate", "low", "failed") %in% names(diagnostic@confidence$genes)))
  expect_identical(diagnostic@gene_outcomes$outcome,
    c("adjusted", "unsupported", "failed"))
  expect_true(all(c("preparation", "normalization", "reference",
    "final_ql_fit",
    "contrast_moderation", "mapping", "diagnostics", "total") %in%
    diagnostic@timings$stage))
})
