test_that("adjusted counts keep their contracts", {
  z <- combatrefql_test_fixtures()[[1]]
  a <- combat_ref_ql(z$counts, z$batch, z$group, reference = "1", verbose = FALSE)
  b <- combat_ref_ql(z$counts, z$batch, z$group, reference = "1", verbose = FALSE)
  expect_identical(a@counts, b@counts)
  expect_identical(dimnames(a@counts), dimnames(z$counts))
  expect_identical(a@counts[, z$batch == 1], z$counts[, z$batch == 1])
  unsupported <- a@gene_status$status != "adjusted"
  expect_identical(a@counts[unsupported, ], z$counts[unsupported, ])
  expect_true(all(is.finite(a@counts) & a@counts >= 0 &
    a@counts == round(a@counts)))
  # edgeR divides by counts, and 1 / -0 is -Inf.
  expect_true(all(1 / a@counts > 0))
  expect_identical(is.na(a@gene_status$noise_factor), unsupported)
  expect_true(all(a@gene_status$noise_factor[!unsupported] >= 1))
})

test_that("genes without support in one batch are identified", {
  batch <- factor(rep(c("A", "B"), each = 3))
  counts <- matrix(1:60, 10, 6)
  counts[1, batch == "B"] <- 0
  keep <- combatrefql:::assess_support(counts, batch)
  expect_false(keep[1])
  expect_true(all(keep[-1]))
})

test_that("spreading the noise keeps group means", {
  set.seed(8)
  batch <- factor(rep(c("A", "B"), each = 8))
  group <- c("x", rep("y", 7), rep("x", 7), "y")
  counts <- matrix(stats::rnbinom(500 * 16, mu = 500, size = 2), 500,
    dimnames = list(paste0("g", 1:500), paste0("s", 1:16)))
  model <- combat_fit(combat_prepare(counts, batch, group, verbose = FALSE), "A",
    verbose = FALSE)
  spread <- suppressWarnings(combat_adjust(model, verbose = FALSE))
  model$uncertainty[] <- 0
  plain <- combat_adjust(model, verbose = FALSE)
  expect_gt(stats::median(spread@gene_status$noise_factor), 1.5)
  cell <- batch == "B" & group == "x"
  ratio <- rowSums(spread@counts[, cell]) / rowSums(plain@counts[, cell])
  expect_equal(stats::median(ratio), 1, tolerance = 0.01)
  expect_lt(stats::mad(ratio), 0.03)
})

test_that("batches without spread of their own carry no noise and warn", {
  set.seed(9)
  batch <- factor(c(rep("A", 6), "B", "B", "C", "C"))
  group <- rep(c("x", "y"), 5)
  counts <- matrix(stats::rnbinom(300 * 10, mu = 200, size = 10), 300,
    dimnames = list(paste0("g", 1:300), paste0("s", 1:10)))
  expect_warning(fit <- combat_ref_ql(counts, batch, group, reference = "A",
    verbose = FALSE), "too few samples")
  expect_true(all(fit@gene_status$noise_factor == 1))
  expect_match(fit@diagnostics$warnings$message, "too few samples")
})

test_that("spreading the noise scales within-group spread", {
  set.seed(5)
  batch <- factor(rep(c("A", "B"), each = 8))
  group <- c("x", "x", rep("y", 6), rep("x", 6), "y", "y")
  counts <- matrix(stats::rnbinom(300 * 16, mu = 2000, size = 50), 300,
    dimnames = list(paste0("g", 1:300), paste0("s", 1:16)))
  model <- combat_fit(combat_prepare(counts, batch, group, verbose = FALSE), "A",
    verbose = FALSE)
  plain <- spread <- model
  plain$uncertainty[] <- 0
  spread$uncertainty[] <- 6
  plain <- combat_adjust(plain, verbose = FALSE)
  spread <- combat_adjust(spread, verbose = FALSE)
  expect_true(all(plain@gene_status$noise_factor == 1))
  expect_gt(stats::median(spread@gene_status$noise_factor), 2)
  cell <- batch == "B" & group == "x"
  ratio <- rowMeans(spread@counts[, cell]) / rowMeans(plain@counts[, cell])
  expect_equal(ratio, rep(1, 300), tolerance = 0.02, ignore_attr = TRUE)
  expect_gt(stats::median(apply(spread@counts[, cell], 1, stats::sd) /
    apply(plain@counts[, cell], 1, stats::sd)), 2)
})

test_that("an ordinary test of adjusted counts is calibrated in a lopsided design", {
  set.seed(6)
  genes <- 2000
  batch <- factor(rep(c("A", "B", "C"), each = 6))
  group <- factor(c(rep("x", 6), rep("y", 6), rep(c("x", "y"), 3)))
  effect <- cbind(0, matrix(stats::rnorm(2 * genes, 0, 0.7), genes))
  counts <- matrix(stats::rnbinom(genes * 18, size = 10,
    mu = stats::rlnorm(genes, 5, 1) * exp(effect[, batch])), genes,
    dimnames = list(paste0("g", seq_len(genes)), paste0("s", 1:18)))
  model <- combat_fit(combat_prepare(counts, batch, group, verbose = FALSE), "A",
    verbose = FALSE)
  false_alarms <- function(model) {
    y <- edgeR::normLibSizes(edgeR::DGEList(combat_adjust(model, verbose = FALSE)@counts))
    design <- stats::model.matrix(~ group)
    mean(edgeR::glmQLFTest(edgeR::glmQLFit(y, design))$table$PValue < 0.05)
  }
  expect_lt(false_alarms(model), 0.08)
  model$uncertainty[] <- 0
  expect_gt(false_alarms(model), 0.15)
})

test_that("genes that cannot be adjusted keep their original row", {
  z <- combatrefql_test_fixtures()[[1]]
  model <- combat_fit(combat_prepare(z$counts, z$batch, z$group, verbose = FALSE), "1",
    verbose = FALSE)
  model$contrasts$posterior_delta[1:2] <- c(NA, -1000)
  expect_warning(fit <- combat_adjust(model, verbose = FALSE), "failed for 2 genes")
  failed <- fit@gene_status$status == "failed"
  expect_identical(fit@gene_status$gene[failed], model$contrasts$gene[1:2])
  expect_identical(fit@counts[failed, ], z$counts[failed, ])
  expect_identical(fit@diagnostics$mapping_failures$gene, model$contrasts$gene[1:2])
  expect_equal(fit@diagnostics$outcomes$genes, c(2L, 2L, 2L))
})

test_that("automatic reference and verbose modes are deterministic", {
  z <- combatrefql_test_fixtures()[[1]]
  quiet <- testthat::capture_messages(a <- combat_ref_ql(z$counts,z$batch,z$group,verbose=FALSE))
  verbose <- testthat::capture_messages(b <- combat_ref_ql(z$counts,z$batch,z$group,verbose=TRUE))
  expect_length(quiet,0L); expect_gt(length(verbose),0L)
  expect_true(any(grepl("Checked|Estimated|Adjusted", verbose)))
  expect_false(any(grepl("reference candidate|gene chunks|Fitted preliminary model|Fitted final model|Mapped batch", verbose)))
  expect_identical(a@counts,b@counts)
  expect_equal(sum(a@diagnostics$batches$selected),1L)
})

test_that("a gene that is silent in one group is still corrected", {
  set.seed(7)
  batch <- factor(rep(c("A", "B"), each = 8))
  group <- rep(c("x", "y"), 8)
  counts <- matrix(stats::rnbinom(200 * 16, mu = 100, size = 20), 200,
    dimnames = list(paste0("g", 1:200), paste0("s", 1:16)))
  counts[1, ] <- ifelse(group == "x", 0, ifelse(batch == "A", 50, 400))
  fit <- combat_ref_ql(counts, batch, group, reference = "A", verbose = FALSE)
  expect_identical(fit@gene_status$status[1], "adjusted")
  expect_lt(mean(fit@counts[1, batch == "B" & group == "y"]), 100)
  expect_true(all(fit@counts[1, group == "x"] == 0))
})

test_that("rounding keeps group totals", {
  x <- rbind(c(0.3, 0.4, 0.3), c(0, 0.3, 0.3), c(1.5, 2.25, 7.25), c(4, 0, 9),
    c(0.2, 0.1, 0.1))
  rounded <- combatrefql:::round_keeping_sums(x)
  expect_identical(rounded, rbind(c(0, 1, 0), c(0, 1, 0), c(2, 2, 7), c(4, 0, 9),
    c(0, 0, 0)))
  expect_identical(combatrefql:::round_keeping_sums(matrix(c(0.4, 0.6, 2))),
    matrix(c(0, 1, 2)))

  # A large fold change survives in a gene that the reference hardly expresses.
  set.seed(10)
  batch <- factor(rep(c("A", "B"), each = 8))
  group <- rep(c("x", "y"), 8)
  counts <- matrix(stats::rnbinom(300 * 16, mu = 100, size = 20), 300,
    dimnames = list(paste0("g", 1:300), paste0("s", 1:16)))
  counts[1:50, batch == "A"] <- stats::rpois(50 * 8, 0.3)
  counts[1:50, batch == "B" & group == "y"] <-
    stats::rnbinom(50 * 4, mu = 400, size = 20)
  fit <- combat_ref_ql(counts, batch, group, reference = "A", verbose = FALSE)
  low <- fit@gene_status$status[1:50] == "adjusted"
  total <- function(g) sum(fit@counts[1:50, batch == "B" & group == g][low, ])
  expect_gt(total("y") / total("x"), 2)
})

test_that("a later analysis finds the estimates of the full model", {
  set.seed(12)
  genes <- 500
  batch <- factor(rep(c("A", "B", "C"), each = 8))
  group <- factor(rep(c("x", "y", "x", "y", "x", "y"), c(6, 2, 2, 6, 4, 4)))
  effect <- cbind(0, matrix(stats::rnorm(2 * genes, 0, 0.5), genes))
  counts <- matrix(stats::rnbinom(genes * 24, size = 10,
    mu = stats::rlnorm(genes, 7, 0.5) * exp(effect[, batch])), genes,
    dimnames = list(paste0("g", seq_len(genes)), paste0("s", 1:24)))
  fit <- combat_ref_ql(counts, batch, group, reference = "A", verbose = FALSE)
  estimate <- function(counts, design) {
    y <- edgeR::normLibSizes(edgeR::DGEList(counts), method = "TMMwsp")
    fit <- edgeR::glmFit(y, design, dispersion = 0.1, prior.count = 0)
    fit$coefficients[, "groupy"]
  }
  full <- estimate(counts, stats::model.matrix(~ batch + group))
  later <- estimate(fit@counts, stats::model.matrix(~ group))
  expect_gt(stats::cor(full, later), 0.98)
  difference <- later - full
  expect_lt(stats::mad(difference), 0.15 * stats::sd(full))
})

test_that("batches of one sample are corrected with and without groups", {
  set.seed(13)
  batch <- factor(c(rep("A", 10), "B", "C", "D"))
  group <- rep(c("x", "y"), length.out = 13)
  counts <- matrix(stats::rnbinom(300 * 13, mu = 200, size = 10), 300,
    dimnames = list(paste0("g", 1:300), paste0("s", 1:13)))
  counts[, batch == "B"] <- 3 * counts[, batch == "B"] *
    rep(c(1, 2), each = 150)
  for (biology in list(NULL, group)) {
    fit <- suppressWarnings(combat_ref_ql(counts, batch, biology,
      reference = "A", verbose = FALSE))
    expect_true(all(fit@gene_status$status == "adjusted"))
    expect_identical(fit@diagnostics$dispersion$status,
      c("estimated", "borrowed", "borrowed", "borrowed"))
    fold <- log2((fit@counts[, "s11"] + 1) / rowMeans(counts[, batch == "A"]))
    expect_lt(abs(stats::median(fold[1:150]) - stats::median(fold[151:300])), 0.5)
  }
})
