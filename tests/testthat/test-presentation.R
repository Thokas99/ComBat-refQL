test_that("startup banner is versioned and suppressible", {
  attach <- getFromNamespace(".onAttach", "combatrefql")
  version <- as.character(utils::packageVersion("combatrefql"))
  expect_message(attach(.libPaths()[1L], "combatrefql"),
    paste0("ComBat-refQL ", version), fixed = TRUE)
  expect_silent(suppressPackageStartupMessages(
    attach(.libPaths()[1L], "combatrefql")))
})

messages_of <- function(code)
  paste(testthat::capture_messages(code), collapse = "\n")

test_that("the drawing is for interactive sessions and works without Unicode", {
  expect_no_match(startup_message("1.2.3", drawn = FALSE), "\n")
  old <- options(cli.unicode = FALSE, cli.num_colors = 1L)
  on.exit(options(old))
  drawn <- startup_message("1.2.3", drawn = TRUE)
  expect_match(drawn, "version 1.2.3", fixed = TRUE)
  expect_true(all(utf8ToInt(drawn) < 128L))
  expect_lte(max(nchar(strsplit(drawn, "\n")[[1L]])), 72L)
})

test_that("a run shows each step and ends with the summary", {
  z <- combatrefql_test_fixtures()[[1L]]
  fractional <- z$counts
  fractional[1L, 1L] <- fractional[1L, 1L] + 0.25
  output <- messages_of(
    combat_ref_ql(fractional, z$batch, z$group, reference = "1"))

  expect_match(output, paste0("(?s)",
    "Checked 6 genes in 8 samples from 2 batches \\[[0-9.]+s\\].*",
    "Normalised the library sizes \\[.*",
    "Reference: 1 \\(your choice\\) \\[.*",
    "Fitted the model to 4 genes \\[.*",
    "Estimated 4 batch effects \\[.*",
    "Adjusted 4 genes in 1 batch \\[.*",
    "Checked the result \\[.*",
    "ComBat-refQL summary"), perl = TRUE)
  expect_match(output, "Rounded 1 fractional value in 1 gene\n")
  expect_no_match(output, "Checking")
  expect_match(messages_of(combat_ref_ql(z$counts, z$batch, z$group)),
    "Reference: [12] \\(least variable\\)")
  old <- options(cli.dynamic = TRUE)
  on.exit(options(old))
  live <- messages_of(combat_ref_ql(z$counts, z$batch, z$group))
  expect_match(live, "(?s)Checking the counts.*Checked 6 genes", perl = TRUE)
  expect_silent(combat_ref_ql(z$counts, z$batch, z$group, reference = "1",
    verbose = FALSE))
  expect_silent(suppressMessages(combat_ref_ql(z$counts, z$batch, z$group)))
})

test_that("each stage shows its own steps unless verbose is FALSE", {
  z <- combatrefql_test_fixtures()[[1L]]
  shown <- messages_of(prepared <- combat_prepare(z$counts, z$batch, z$group))
  expect_match(shown, "(?s)Checked 6 genes.*Normalised", perl = TRUE)
  shown <- messages_of(model <- combat_fit(prepared, "1"))
  expect_match(shown, "(?s)Reference: 1.*Fitted.*Estimated 4", perl = TRUE)
  expect_match(messages_of(combat_adjust(model)),
    "(?s)Adjusted 4 genes.*Checked the result", perl = TRUE)
  expect_silent(combat_adjust(combat_fit(combat_prepare(z$counts, z$batch,
    z$group, verbose = FALSE), verbose = FALSE), verbose = FALSE))
  bad <- "combatrefql_input_error"
  expect_error(combat_prepare(z$counts, z$batch, verbose = NA), class = bad)
  expect_error(combat_fit(prepared, verbose = NA), class = bad)
  expect_error(combat_adjust(model, verbose = NA), class = bad)
  expect_error(combat_ref_ql(z$counts, z$batch, verbose = NA), class = bad)
})

test_that("low-confidence corrections come with a hint", {
  z <- combatrefql_test_fixtures()[[1L]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, reference = "1",
    verbose = FALSE)
  labels <- fit@diagnostics$correction_confidence$confidence_label
  labels[] <- "high"
  fit@diagnostics$correction_confidence$confidence_label <- labels
  expect_no_match(messages_of(print(fit)), "have low confidence|has low confidence")
  labels[1L] <- "low"
  fit@diagnostics$correction_confidence$confidence_label <- labels
  expect_match(messages_of(print(fit)), "1 correction has low confidence, see")
})

test_that("names with braces are shown as they are", {
  z <- combatrefql_test_fixtures()[[1L]]
  batch <- paste0("{", z$batch, "}")
  output <- messages_of(fit <- combat_ref_ql(z$counts, batch, z$group,
    reference = "{1}"))
  expect_match(output, "Reference: {1} (your choice)", fixed = TRUE)
  expect_match(messages_of(print(fit)), "Reference: {1}", fixed = TRUE)
})

test_that("stages print a short description, not their contents", {
  z <- combatrefql_test_fixtures()[[1L]]
  prepared <- combat_prepare(z$counts, z$batch, z$group, verbose = FALSE)
  model <- combat_fit(prepared, reference = "1", verbose = FALSE)
  expect_output(shown <- messages_of(print(prepared)), NA)
  expect_match(shown, "Prepared 6 genes")
  expect_output(shown <- messages_of(print(model)), NA)
  expect_match(shown, "against reference 1")
})

test_that("printing is compact and shows warnings in full", {
  z <- combatrefql_test_fixtures()[[1L]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, reference = "1",
    verbose = FALSE)
  printed <- messages_of(print(fit))
  expect_match(printed, "6 genes × 8 samples in 2 batches, 2 groups")
  expect_match(printed, "Reference: 1 (your choice)", fixed = TRUE)
  expect_match(printed, "Adjusted: 4 genes (66.7%)", fixed = TRUE)
  expect_match(printed, "Unchanged: 2 genes (33.3%)", fixed = TRUE)
  expect_no_match(printed, "Failed")
  fit@diagnostics$warnings <- warning_table("mapping", "Look at {this}.")
  expect_match(messages_of(print(fit)), "Look at {this}.", fixed = TRUE)
  expect_match(messages_of(print(summary(fit))), "Look at {this}.", fixed = TRUE)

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
