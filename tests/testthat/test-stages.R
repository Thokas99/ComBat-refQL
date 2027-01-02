test_that("the stages and the single call give the same result", {
  z <- combatrefql_test_fixtures()[[1L]]
  prepared <- combat_prepare(z$counts, z$batch, z$group, verbose = FALSE)
  for (reference in list(NULL, "2")) {
    staged <- combat_adjust(combat_fit(prepared, reference, verbose = FALSE),
      verbose = FALSE)
    whole <- combat_ref_ql(z$counts, z$batch, z$group, reference = reference,
      verbose = FALSE)
    for (slot in c("counts", "specification", "samples", "gene_status", "model"))
      expect_identical(S7::prop(staged, slot), S7::prop(whole, slot))
  }
  shown <- paste(testthat::capture_messages(print(prepared)), collapse = "")
  expect_match(shown, "4 genes can be adjusted")
  shown <- paste(testthat::capture_messages(print(combat_fit(prepared, "2",
    verbose = FALSE))), collapse = "")
  expect_match(shown, "batch 2 (your choice)", fixed = TRUE)
})

test_that("custom batch effects are applied and checked", {
  z <- combatrefql_test_fixtures()[[1L]]
  prepared <- combat_prepare(z$counts, z$batch, z$group, verbose = FALSE)
  model <- combat_fit(prepared, "1", verbose = FALSE)
  doubled <- none <- reordered <- model
  none$contrasts$posterior_delta[] <- 0
  doubled$contrasts$posterior_delta[] <- log(2)
  change <- function(model) sum(combat_adjust(model, verbose = FALSE)@counts[,
    z$batch == 2])
  expect_equal(change(doubled) / change(none), 0.5, tolerance = 0.1)

  reordered$contrasts <- reordered$contrasts[rev(seq_len(nrow(model$contrasts))), ]
  expect_error(combat_adjust(reordered, verbose = FALSE),
    class = "combatrefql_input_error")
  expect_error(combat_adjust(list(), verbose = FALSE), class = "combatrefql_input_error")
  expect_error(combat_fit(z$counts, verbose = FALSE), class = "combatrefql_input_error")
})
