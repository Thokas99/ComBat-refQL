test_that("the stages and the single call give the same result", {
  z <- combatrefql_test_fixtures()[[1L]]
  prepared <- combat_prepare(z$counts, z$batch, z$group)
  for (reference in list(NULL, "2")) {
    staged <- combat_adjust(combat_fit(prepared, reference))
    whole <- combat_ref_ql(z$counts, z$batch, z$group, reference = reference,
      verbose = FALSE)
    for (slot in c("counts", "specification", "samples", "gene_status", "model"))
      expect_identical(S7::prop(staged, slot), S7::prop(whole, slot))
  }
  expect_message(print(prepared), "4 genes can be adjusted")
  expect_message(print(combat_fit(prepared, "2")), "reference 2 \\(explicit\\)")
})

test_that("custom batch effects are applied and checked", {
  z <- combatrefql_test_fixtures()[[1L]]
  model <- combat_fit(combat_prepare(z$counts, z$batch, z$group), "1")
  doubled <- none <- reordered <- model
  none$contrasts$posterior_delta[] <- 0
  doubled$contrasts$posterior_delta[] <- log(2)
  change <- function(model) sum(combat_adjust(model)@counts[, z$batch == 2])
  expect_equal(change(doubled) / change(none), 0.5, tolerance = 0.1)

  reordered$contrasts <- reordered$contrasts[rev(seq_len(nrow(model$contrasts))), ]
  expect_error(combat_adjust(reordered), class = "combatrefql_input_error")
  expect_error(combat_adjust(list()), class = "combatrefql_input_error")
  expect_error(combat_fit(z$counts), class = "combatrefql_input_error")
})
