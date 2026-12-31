test_that("one call returns validated lightweight S7 objects", {
  z <- combatrefql_test_fixtures()[[1]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, reference = "1", verbose = FALSE)
  expect_true(S7::S7_inherits(fit, CombatRefQLFit))
  expect_identical(dim(fit@counts), dim(z$counts))
  expect_identical(dimnames(fit@counts), dimnames(z$counts))
  expect_true(is.double(fit@counts))
  expect_true(S7::S7_inherits(summary(fit), CombatRefQLSummary))
  expect_false(any(c("fitted_means", "reference_means", "counts") %in% names(fit@model)))
  expect_error(CombatRefQLFit(counts = matrix(-1, 1, 1), specification = data.frame(reference_batch="x"), samples=data.frame(sample="s",batch="x"), gene_status=data.frame(gene="g"), diagnostics=list(), call=quote(x()), model=list()), "invalid")
})

test_that("old API and plotting are absent", {
  expect_false(exists("combat_ref", asNamespace("combatrefql"), inherits = FALSE))
  expect_false(any(grepl("combatref", methods("plot"))))
  expect_setequal(getNamespaceExports("combatrefql"), c("combat_ref_ql", "combat_prepare", "combat_fit", "combat_adjust", "CombatRefQLFit", "CombatRefQLSummary"))
})

test_that("fit and summary printing orient without replay", {
  z <- combatrefql_test_fixtures()[[1]]
  fit <- combat_ref_ql(z$counts, z$batch, z$group, reference = "1", verbose = FALSE)
  out <- testthat::capture_messages(print(fit))
  expect_match(paste(out, collapse="\n"), "(?s)ComBat-refQL fit.*Data.*Reference.*Outcome.*Confidence.*Runtime", perl=TRUE)
  expect_equal(sum(grepl("Reference", out)), 1L)
  sum_out <- testthat::capture_messages(print(summary(fit)))
  expect_match(paste(sum_out, collapse="\n"), "(?s)Design.*Reference.*Batch adjustment.*Gene outcomes.*Correction confidence.*Runtime", perl=TRUE)
  expect_false(any(grepl("edgeR model|Model-fitting pipeline|Timing", sum_out)))
})

test_that("reporter supports only Boolean verbosity", {
  reporter <- new_reporter(TRUE)
  output <- testthat::capture_messages(reporter$outcome(4, 2, 0))
  expect_match(paste(output, collapse = "\n"),
    "Adjusted 4 | Unchanged 2 | Failed 0", fixed = TRUE)
  expect_length(testthat::capture_messages(new_reporter(FALSE)$outcome(4, 2, 0)), 0L)
})
