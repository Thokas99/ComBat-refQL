test_that("fractional counts round by default and are audited", {
  z <- combatrefql_test_fixtures()[[1]]; z$counts[1,1] <- z$counts[1,1] + 0.4
  fit <- combat_ref_ql(z$counts, z$batch, z$group, reference="1", verbose=FALSE)
  action <- fit@diagnostics$input_actions[1,]
  expect_equal(action$affected_values, 1)
  expect_equal(action$affected_genes, 1)
  expect_equal(action$maximum_absolute_change, 0.4)
  expect_true(action$lossy)
  expect_error(combat_ref_ql(z$counts,z$batch,z$group,fractional_counts="error",verbose=FALSE), class="combatrefql_input_error")
})
test_that("invalid counts and normalized scale have typed errors", {
  z <- combatrefql_test_fixtures()[[1]]
  bad <- z$counts; bad[1,1] <- -1
  expect_error(combat_ref_ql(bad,z$batch,z$group,verbose=FALSE), class="combatrefql_input_error")
  normalized <- matrix(seq(0.1, 9.6, length.out=length(z$counts)), nrow=nrow(z$counts), dimnames=dimnames(z$counts))
  expect_error(combat_ref_ql(normalized,z$batch,z$group,verbose=FALSE), class="combatrefql_input_error")
})

test_that("plausible sparse fractional estimated counts remain accepted", {
  z <- combatrefql_test_fixtures()[[1]]
  estimated <- z$counts + ifelse(z$counts > 0, 0.25, 0)
  fit <- combat_ref_ql(estimated, z$batch, z$group, reference = "1",
    verbose = FALSE)
  expect_s7_class(fit, CombatRefQLFit)
  expect_gt(fit@diagnostics$input_actions$affected_values, 0)
})

test_that("named metadata reorder and bad alignment is typed", {
  z <- combatrefql_test_fixtures()[[1]]
  b <- setNames(z$batch, colnames(z$counts)); b <- b[rev(names(b))]
  fit <- combat_ref_ql(z$counts,b,z$group,reference="1",verbose=FALSE)
  expect_identical(fit@samples$batch, as.character(factor(z$batch)))
  names(b)[1] <- "wrong"
  expect_error(combat_ref_ql(z$counts,b,z$group,verbose=FALSE), class="combatrefql_alignment_error")
})

test_that("design and reference failures have fields", {
  z <- combatrefql_test_fixtures()[[1]]
  err <- expect_error(combat_ref_ql(z$counts,z$batch,z$batch,verbose=FALSE), class="combatrefql_design_error")
  expect_true(!is.null(err$rank) && !is.null(err$residual_df))
  err <- expect_error(combat_ref_ql(z$counts,z$batch,z$group,reference="missing",verbose=FALSE), class="combatrefql_reference_error")
  expect_identical(err$stage, "reference")
})

test_that("verbose is a single logical value", {
  z <- combatrefql_test_fixtures()[[1]]
  for (value in list("quiet", "yes", 1, NA)) {
    expect_error(
      combat_ref_ql(z$counts, z$batch, verbose = value),
      class = "combatrefql_input_error", regexp = "verbose")
  }
})

covariate_fixture <- function() {
  set.seed(5)
  counts <- matrix(stats::rnbinom(200 * 24, mu = 80, size = 8), 200,
    dimnames = list(paste0("g", 1:200), paste0("s", 1:24)))
  list(counts = counts, batch = rep(c("A", "B", "C"), each = 8),
    group = rep(c("x", "y"), 12), age = stats::rnorm(24, 50, 12),
    frame = function(...) data.frame(..., row.names = colnames(counts)))
}

test_that("covariates cannot be hidden by batch, group or each other", {
  z <- covariate_fixture()
  fit <- function(covariates, group = z$group) combat_ref_ql(z$counts, z$batch,
    group, covariates, verbose = FALSE)
  duplicated <- z$frame(a = z$age, b = rev(z$age))
  names(duplicated) <- c("a", "a")
  for (covariates in list(z$frame(batch = z$age), z$frame(group = z$age),
      duplicated))
    expect_error(fit(covariates), class = "combatrefql_input_error",
      regexp = "unique column names")
  # Without `group` the name is free, and the covariate reaches the design.
  expect_true("group" %in%
    colnames(fit(z$frame(group = z$age), group = NULL)@model$design_matrix))
})

test_that("the unit and origin of a covariate do not change the adjustment", {
  z <- covariate_fixture()
  fit <- function(age) combat_ref_ql(z$counts, z$batch, z$group,
    z$frame(age = age), verbose = FALSE)@counts
  expected <- fit(z$age)
  # Rounding noise in the scaled column can move a count across a rounding
  # boundary, never further.
  for (age in list(z$age * 1e7, z$age * 1e-9, z$age + 1e6)) {
    difference <- abs(fit(age) - expected)
    expect_lte(max(difference), 1)
    expect_lt(mean(difference > 0), 0.001)
  }
  dates <- as.Date("2020-01-01") + 1:24
  expect_identical(fit(dates), fit(1:24))
  expect_error(fit(replace(z$age, 1, Inf)), class = "combatrefql_input_error",
    regexp = "infinite")
})

test_that("redundant biology is dropped but confounding with batch is an error", {
  z <- covariate_fixture()
  expected <- combat_ref_ql(z$counts, z$batch, z$group,
    z$frame(age = z$age), verbose = FALSE)
  expect_warning(fit <- combat_ref_ql(z$counts, z$batch, z$group,
    z$frame(age = z$age, months = 12 * z$age, treated = z$group == "y"),
    verbose = FALSE), "months, treatedTRUE")
  expect_identical(fit@counts, expected@counts)
  expect_match(fit@diagnostics$warnings$message, "repeat other")
  for (covariates in list(z$frame(site = z$batch), z$frame(late = z$batch == "C"),
      z$frame(late = z$batch == "C", again = z$batch == "C")))
    expect_error(combat_ref_ql(z$counts, z$batch, z$group, covariates,
      verbose = FALSE), class = "combatrefql_design_error")
})

test_that("a sample that rounds to all zero is an input error", {
  z <- covariate_fixture()
  z$counts[, 1] <- 0
  z$counts[1:50, 1] <- 0.4
  expect_error(combat_ref_ql(z$counts, z$batch, verbose = FALSE),
    class = "combatrefql_input_error", regexp = "after rounding")
})

test_that("matrix covariates, rounding noise and braces in names are handled", {
  z <- covariate_fixture()
  run <- function(covariates, ...) combat_ref_ql(z$counts, z$batch, ...,
    covariates = covariates, verbose = FALSE)

  matrix_covariate <- z$frame(age = z$age)
  matrix_covariate$spline <- stats::poly(z$age, 2)
  matrix_covariate$age <- NULL
  expect_true(all(c("spline1", "spline2") %in%
    colnames(run(matrix_covariate)@model$design_matrix)))

  noisy <- run(z$frame(w = rep(c(0.3, 0.1 + 0.2, 0.3), 8)))
  expect_identical(noisy@counts, run(NULL)@counts)
  expect_match(noisy@diagnostics$input$constant_terms_dropped, "w")

  arm <- z$frame(arm = ifelse(z$group == "y", "trt{hr}", "ctl"))
  expect_warning(run(arm, group = z$group), "armtrt{hr}", fixed = TRUE)
  infinite <- z$frame(x = replace(z$age, 1, Inf))
  names(infinite) <- "v{x}"
  expect_error(run(infinite), "v{x}", fixed = TRUE,
    class = "combatrefql_input_error")

  expect_true("huge" %in%
    colnames(run(z$frame(huge = z$age * 1e200))@model$design_matrix))
  expect_error(run(z$frame(x = complex(real = z$age))),
    class = "combatrefql_input_error", regexp = "complex")
})

test_that("names cannot be misread as code, sample order or another gene", {
  z <- combatrefql_test_fixtures()[[1L]]
  braces <- paste0("{", z$batch, "}")
  shown <- testthat::capture_messages(combat_ref_ql(z$counts, braces, z$group))
  expect_match(paste(shown, collapse = "\n"), "reference: batch {", fixed = TRUE)

  # Automatic row names look like sample names "1", "2", ...
  counts <- z$counts
  colnames(counts) <- rev(seq_len(ncol(counts)))
  expect_error(combat_ref_ql(counts, z$batch,
    covariates = data.frame(age = seq_len(ncol(counts))), verbose = FALSE),
    class = "combatrefql_input_error")

  # "g x" in batch "y" and "g" in batch "x y" are different corrections.
  contrast <- data.frame(gene = c("g x", "g"), source_batch = c("y", "x y"),
    ql_se = 1, posterior_se = 1, shrinkage_weight = 1, valid = TRUE)
  confidence <- make_correction_confidence(contrast,
    list(failures = data.frame(gene = "g", source_batch = "x y")),
    factor(c("y", "x y")), "r")
  expect_equal(confidence$mapping_valid, c(TRUE, FALSE))
})

test_that("covariates whose column names clash count as separate terms", {
  z <- covariate_fixture()
  run <- function(name) {
    covariates <- z$frame(site = factor(rep(1:2, length.out = length(z$age))),
      other = z$age)
    names(covariates)[2L] <- name
    combat_ref_ql(z$counts, z$batch, covariates = covariates, verbose = FALSE)
  }
  expect_identical(run("site2")@counts, run("dose")@counts)
})

test_that("unused levels and dropped terms are recorded by name", {
  z <- combatrefql_test_fixtures()[[1L]]
  batch <- factor(z$batch, levels = c(1, 2, 9))
  group <- factor(z$group, levels = c(unique(as.character(z$group)), "zz"))
  covariates <- data.frame(k = factor(paste0("{", z$group, "}")),
    row.names = colnames(z$counts))
  expect_warning(prepared <- combat_prepare(z$counts, batch, group, covariates,
    verbose = FALSE),
    "k{", fixed = TRUE)
  expect_equal(prepared$input$unused_factor_levels, "batch:9,group:zz")
  expect_no_match(prepared$design$warnings$message, "{{", fixed = TRUE)
  expect_equal(combat_prepare(z$counts, z$batch,
    verbose = FALSE)$input$unused_factor_levels, "")
})

test_that("a batch of the wrong shape or length is described", {
  z <- combatrefql_test_fixtures()[[1L]]
  message_of <- function(batch) {
    error <- expect_error(combat_ref_ql(z$counts, batch, verbose = FALSE),
      class = "combatrefql_alignment_error")
    expect_identical(error$stage, "alignment")
    gsub("\\s+", " ", conditionMessage(error))
  }
  for (batch in list(matrix(z$batch, 4L), data.frame(batch = z$batch))) {
    expect_match(message_of(batch), "vector with one value per sample.", fixed = TRUE)
    expect_no_match(message_of(batch), "value for|values for")
  }
  expect_match(message_of(1), "has 1 value for 8 samples", fixed = TRUE)
  expect_match(message_of(z$batch[-1L]), "has 7 values for 8 samples", fixed = TRUE)
})
