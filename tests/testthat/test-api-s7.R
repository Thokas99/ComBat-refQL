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
  out <- paste(testthat::capture_messages(print(fit)), collapse = "\n")
  expect_match(out, "(?s)ComBat-refQL fit.*explained by batch.*Adjusted.*Next", perl = TRUE)
  out <- paste(testthat::capture_messages(print(summary(fit))), collapse = "\n")
  expect_match(out, "(?s)ComBat-refQL summary.*explained by batch.*Batches.*Model.*Runtime",
    perl = TRUE)
})
