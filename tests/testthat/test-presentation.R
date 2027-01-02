test_that("startup banner is versioned and suppressible", {
  attach <- getFromNamespace(".onAttach", "combatrefql")
  version <- as.character(utils::packageVersion("combatrefql"))
  expect_message(attach(.libPaths()[1L], "combatrefql"),
    version, fixed = TRUE)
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

text_of <- function(code)
  paste(testthat::capture_messages(code), collapse = "")

test_that("a run ends with what was achieved and what to do next", {
  unicode <- options(cli.unicode = TRUE)
  on.exit(options(unicode), add = TRUE)
  z <- combatrefql_test_fixtures()[[1L]]
  fractional <- z$counts
  fractional[1L, 1L] <- fractional[1L, 1L] + 0.25
  output <- text_of(
    combat_ref_ql(fractional, z$batch, z$group, reference = "1"))

  expect_match(output, paste0("(?s)",
    "ComBat-refQL \u2500+ 6 genes, 8 samples, 2 batches \u2500.*",
    "Checked the counts \\[[0-9.]+s\\]\n[^\n]*Normalised the library sizes \\[.*",
    "Chose the reference: batch 1 \\(your choice\\) \\[.*",
    "Fitted the model to 4 genes \\[.*",
    "Estimated the batch effects \\[.*",
    "Adjusted 4 genes in 1 batch \\[.*",
    "Checked the result \\[.*",
    "Summary \u2500+ [0-9.]+ s .*",
    "explained\\s+by\\s+batch\\s+alone\\s+and\\s+",
    "by\\s+group\\s+alone,\\s+in\\s+%\\s+of\\s+all\\s+differences\\s+",
    "before\\s+adjustment\\s+\\(adjusted\\s+genes\\s+only\\)\n",
    " +Before +After\nBatch +\u2501+ (<1|[0-9]+)%.*\nGroup +\u2501+.*",
    "Adjusted 4 of 6 genes to batch 1, whose counts are unchanged.*",
    "2 genes have no counts in some batch and kept their original counts.*",
    "Rounded 1 fractional value in 1 gene.*",
    "Next \u2500.*use\\s+the\\s+adjusted\\s+counts\\s+of\\s+the\\s+adjusted\\s+genes.*",
    "use the original counts, with batch in the model.*",
    "Plots: `ggplot2::autoplot\\(fit\\)`.*Details: `summary\\(fit\\)`"), perl = TRUE)
  expect_no_match(output, "Checking|Corrections|Variability")
  expect_match(text_of(combat_ref_ql(z$counts, z$batch, z$group)),
    "reference: batch [12] \\(least variable\\)")
  old <- options(cli.dynamic = TRUE)
  on.exit(options(old), add = TRUE)
  live <- text_of(combat_ref_ql(z$counts, z$batch, z$group))
  expect_match(live, "(?s)Checking the counts.*Checked the counts", perl = TRUE)
  expect_silent(combat_ref_ql(z$counts, z$batch, z$group, reference = "1",
    verbose = FALSE))
  expect_silent(suppressMessages(combat_ref_ql(z$counts, z$batch, z$group)))
})

test_that("each stage shows its own steps unless verbose is FALSE", {
  z <- combatrefql_test_fixtures()[[1L]]
  shown <- messages_of(prepared <- combat_prepare(z$counts, z$batch, z$group))
  expect_match(shown, "(?s)6 genes, 8 samples.*Checked the counts.*Normalised",
    perl = TRUE)
  shown <- messages_of(model <- combat_fit(prepared, "1"))
  expect_match(shown, "(?s)Chose the reference: batch 1.*Fitted.*Estimated", perl = TRUE)
  expect_no_match(shown, "ComBat-refQL")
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

test_that("invalid input reaches the usual error, not the title", {
  z <- combatrefql_test_fixtures()[[1L]]
  for (input in list(list(NULL, z$batch), list(1:8, z$batch), list(z$counts, NULL),
    list(z$counts, as.list(1:3)), list(z$counts, matrix(z$batch)))) {
    failed <- function(verbose) tryCatch(suppressMessages(
      combat_prepare(input[[1L]], input[[2L]], verbose = verbose)), error = identity)
    expect_s3_class(failed(TRUE), "combatrefql_error")
    expect_identical(conditionMessage(failed(TRUE)), conditionMessage(failed(FALSE)))
  }
})

# A summary with chosen outcomes, for results that a small run cannot produce.
summary_with <- function(adjusted, unsupported, failed, high = 0L, moderate = 0L,
                         low = 0L, group = TRUE) {
  z <- combatrefql_test_fixtures()[[1L]]
  shown <- summary(combat_ref_ql(z$counts, z$batch, z$group, reference = "1",
    verbose = FALSE))
  genes <- shown@gene_outcomes
  genes$genes <- c(adjusted, unsupported, failed)
  shown@gene_outcomes <- genes
  shown@confidence$genes <- table(factor(rep(c("high", "moderate", "low"),
    c(high, moderate, low)), c("high", "moderate", "low", "failed")))
  if (!group) {
    overview <- shown@overview
    overview$groups <- 0L
    overview$group_share_before <- overview$group_share_after <- NA_real_
    shown@overview <- overview
  }
  shown
}

test_that("the advice fits what was adjusted", {
  z <- combatrefql_test_fixtures()[[1L]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, reference = "1",
    verbose = FALSE)
  output <- gsub("\\s+", " ", text_of(print(fit)))
  expect_match(output, paste("They still differ between batches:",
    "leave them out of clustering and PCA"), fixed = TRUE)
  expect_match(output, "before adjustment (adjusted genes only)", fixed = TRUE)
  code <- regmatches(output, regexpr("fit@counts\\[[^`]+\\]", output))
  expect_identical(eval(parse(text = code)),
    fit@counts[fit@gene_status$status == "adjusted", ])
  expect_identical(nrow(eval(parse(text = code))), 4L)

  all <- text_of(print_next(summary_with(6L, 0L, 0L, high = 6L)))
  expect_match(all, "counts, `fit@counts`|counts,\\s+`fit@counts`")
  expect_no_match(all, "gene_status|leave")
  expect_no_match(text_of(print(summary_with(6L, 0L, 0L, high = 6L))),
    "adjusted genes only")
  printed <- function(x) text_of(print_next(x))
  none <- printed(summary_with(0L, 2L, 4L))
  expect_no_match(none, "Clustering|autoplot")
  expect_match(none, "Differential expression.*Details", perl = FALSE)
})

test_that("heading, names and multipliers read right", {
  z <- combatrefql_test_fixtures()[[1L]]
  fit <- combat_ref_ql(z$counts, z$batch, verbose = FALSE)
  expect_match(text_of(print(fit)),
    "Differences between samples explained by batch, in", fixed = TRUE)
  names <- paste0("sequencing_centre_2024_lane_", c("A", "B"))
  for (unicode in c(TRUE, FALSE)) {
    old <- options(cli.unicode = unicode)
    short <- short_name(c(names, "short", strrep("\u5317", 30L)))
    options(old)
    dots <- if (unicode) "\u2026" else "..."
    expect_identical(short[1:2], paste0(if (unicode) "sequencin" else "sequenci",
      dots, if (unicode) "024_lane_" else "24_lane_", c("A", "B")))
    expect_identical(short[3L], "short")
    expect_lte(max(cli::ansi_nchar(short, "width")), 20L)
  }
  batches <- data.frame(batch = c("a", "b"), samples = 4L,
    selected = c(TRUE, FALSE), second_best = c(FALSE, TRUE))
  lines <- batch_bars(batches, data.frame(multiplier = c(1, 0.004),
    status = "ok"))
  expect_match(cli::ansi_strip(lines[3L]), "<0\\.01(\u00d7|x)")
})

test_that("results without corrections, groups or adjusted genes print", {
  output <- gsub("\\s+", " ",
    text_of(print(summary_with(0L, 1L, 4L, group = FALSE))))
  expect_match(output, "4 genes could not be adjusted and kept their original counts")
  expect_match(output, paste("1 gene has no counts in some batch and kept its original counts.",
    "It still differs between batches: leave it out"))
  expect_match(output, "Model")
  expect_no_match(output, "explained by|Adjusted [0-9]+ of|Corrections|Group|groups|NaN")
  output <- text_of(print(summary_with(1L, 0L, 0L, high = 1L)))
  expect_match(output, "Adjusted 1 of 1 gene to batch 1")
  expect_match(output, "1 high, 0 moderate, 0 low confidence", fixed = TRUE)
  expect_match(output, "Corrections")
  expect_no_match(output, "kept")
  shown <- summary_with(4L, 0L, 0L)
  overview <- shown@overview
  overview$batch_share_before <- NaN
  shown@overview <- overview
  expect_no_match(text_of(print(shown)), "explained by")
})

test_that("the bars show every batch, also a very small one", {
  unicode <- options(cli.unicode = TRUE)
  on.exit(options(unicode), add = TRUE)
  batches <- data.frame(batch = c("a", "b", "c"), samples = c(4L, 5L, 1L),
    selected = c(TRUE, FALSE, FALSE), second_best = c(FALSE, TRUE, FALSE))
  dispersion <- data.frame(multiplier = c(1, 0.4, 0.001),
    status = c("ok", "ok", "borrowed"))
  lines <- cli::ansi_strip(batch_bars(batches, dispersion))
  cells <- nchar(gsub("[^\u2501]", "", lines[-1L]))
  expect_identical(cells, c(26L, 10L, 1L))
  expect_match(lines[1L], "Batch +Samples +Variability, compared with the reference")
  expect_match(lines[2L], "1.00\u00d7  reference", fixed = TRUE)
  expect_match(lines[3L], "0.40\u00d7  runner-up", fixed = TRUE)
  expect_match(lines[4L], "dispersion borrowed", fixed = TRUE)
})

test_that("plain, narrow consoles get aligned ASCII that fits", {
  z <- combatrefql_test_fixtures()[[1L]]
  names <- c(strrep("a", 40L), "Z\u00fcrich {1}")
  batch <- names[z$batch]
  old <- options(cli.unicode = FALSE, cli.num_colors = 1L, cli.width = 60L)
  on.exit(options(old))
  output <- text_of({
    fit <- combat_ref_ql(z$counts, batch, z$group, reference = names[2L])
    print(fit)
    print(summary(fit))
    prepared <- combat_prepare(z$counts, batch, z$group)
    print(prepared)
    print(combat_fit(prepared))
  })
  lines <- strsplit(output, "\n")[[1L]]
  expect_lte(max(cli::ansi_nchar(lines, "width")), 60L)
  expect_match(output, "Z\u00fcrich {1}", fixed = TRUE)
  expect_match(output, "aaaaaaaa...aaaaaaaaa", fixed = TRUE)
  expect_no_match(output, strrep("a", 18L), fixed = TRUE)
  others <- gsub("Z\u00fcrich", "", lines)
  expect_true(all(utf8ToInt(paste(others, collapse = "")) < 128L))
  rows <- grep("^(aaa|Z).* 4 +=", lines, value = TRUE)
  expect_gte(length(rows), 2L)
  expect_length(unique(regexpr("4 +=", rows)), 1L)
})

test_that("names with braces are shown as they are", {
  z <- combatrefql_test_fixtures()[[1L]]
  batch <- paste0("{", z$batch, "}")
  output <- messages_of(fit <- combat_ref_ql(z$counts, batch, z$group,
    reference = "{1}"))
  expect_match(output, "batch {1} (your choice)", fixed = TRUE)
  expect_match(messages_of(print(fit)), "to batch {1}, whose", fixed = TRUE)
})

test_that("stages print a short description, not their contents", {
  z <- combatrefql_test_fixtures()[[1L]]
  prepared <- combat_prepare(z$counts, z$batch, z$group, verbose = FALSE)
  model <- combat_fit(prepared, reference = "1", verbose = FALSE)
  expect_output(shown <- text_of(print(prepared)), NA)
  expect_match(shown, paste0("(?s)ComBat-refQL prepared data.*6 genes, 8 samples.*",
    "4 genes can be adjusted.*Next: `combat_fit\\(\\)`"), perl = TRUE)
  expect_output(shown <- text_of(print(model)), NA)
  expect_match(shown, paste0("(?s)ComBat-refQL model.*Reference: batch 1 ",
    "\\(your choice\\).*Variability.*See `\\$batches`.*combat_adjust"), perl = TRUE)
})

test_that("printing is compact and shows warnings in full", {
  z <- combatrefql_test_fixtures()[[1L]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, reference = "1",
    verbose = FALSE)
  printed <- text_of(print(fit))
  expect_match(printed, "6 genes, 8 samples, 2 batches, 2 groups")
  expect_match(printed, "Adjusted 4 of 6 genes to batch 1")
  expect_match(printed, "(?s)explained by batch.*Next", perl = TRUE)
  expect_no_match(printed, "could not|Variability|Model")
  expect_match(text_of(print(summary(fit))), paste0("(?s)ComBat-refQL summary.*",
    "explained by batch.*Batches.*Variability.*Corrections.*high.*[Ss]hrinkage.*Model.*",
    "Reference: batch 1.*Dispersion.*Overlap.*Runtime"), perl = TRUE)
  expect_no_match(text_of(print(summary(fit))), "Next")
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
