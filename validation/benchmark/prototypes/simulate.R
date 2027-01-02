# Simulation with known truth: the current method, the limited-translation
# prototype and batch in the model, tested with edgeR quasi-likelihood.
#   Rscript validation/benchmark/prototypes/simulate.R out.tsv [repeats]
suppressMessages(devtools::load_all(".", quiet = TRUE))
library(edgeR)
source("validation/benchmark/score.R")
source("validation/benchmark/prototypes/variants.R")
args <- commandArgs(TRUE)
repeats <- if (length(args) > 1) as.integer(args[2]) else 10L

# group counts of group 1 per batch, batch sizes, median mean count
designs <- list(
  lopsided_3x6 = list(size = c(6, 6, 6), first = c(5, 1, 3), median = 100),
  strong_2x8 = list(size = c(8, 8), first = c(1, 7), median = 100),
  small_8_3 = list(size = c(8, 3), first = c(0, 2), median = 100),
  low_2x6 = list(size = c(6, 6), first = c(4, 2), median = 4),
  tiny_3x4 = list(size = c(4, 4, 4), first = c(2, 2, 2), median = 100))

simulate <- function(design, planted, genes = 2000L) {
  batch <- factor(rep(seq_along(design$size), design$size))
  group <- unlist(Map(function(n, k) rep(c("1", "2"), c(k, n - k)),
    design$size, design$first))
  base <- stats::rlnorm(genes, log(design$median), 1.5)
  phi <- 0.1 * exp(stats::rnorm(genes, 0, 0.5))
  # Batch effects are heavy tailed (t with 4 df); batch dispersions differ.
  effect <- cbind(0, matrix(0.4 * stats::rt(genes * (length(design$size) - 1), 4),
    genes))
  spread <- c(1, 2, 3)[seq_along(design$size)]
  truth <- numeric(genes)
  if (planted) {
    chosen <- sample.int(genes, genes / 10)
    truth[chosen] <- stats::runif(length(chosen), 0.5, 2) *
      rep_len(c(-1, 1), length(chosen))
  }
  mu <- base * exp(effect[, batch]) * 2^outer(truth, group == "1")
  counts <- matrix(stats::rnbinom(length(mu), mu = mu,
    size = 1 / outer(phi, spread[batch])), genes,
    dimnames = list(paste0("g", seq_len(genes)), paste0("s", seq_along(batch))))
  keep <- filterByExpr(counts, group = batch) &
    colSums(rowsum(t(counts), batch) == 0) == 0
  list(counts = counts[keep, ], batch = batch,
    group = factor(group, c("2", "1")), truth = truth[keep])
}

# Self-check: no limit gives the Gaussian posterior mean, limit 0 changes nothing.
set.seed(1)
check <- simulate(list(size = c(6, 6), first = c(3, 3), median = 50), TRUE, 500L)
model <- suppressWarnings(combat_fit(combat_prepare(check$counts, check$batch,
  check$group)))
delta <- function(m) m$contrasts$posterior_delta
stopifnot(all.equal(delta(limited_model(model, 1e12)),
  delta(prior_model(model, mix = FALSE))),
  all.equal(delta(limited_model(model, 0)), delta(model)))

use <- c("current", "limit003", "limit01", "lfloor3")
for (name in names(designs)) for (i in seq_len(repeats)) for (planted in c(FALSE, TRUE)) {
  set.seed(100 * match(name, names(designs)) + i)
  draw <- simulate(designs[[name]], planted)
  model <- stats::model.matrix(~ group, draw["group"])
  fits <- lapply(stats::setNames(use, use), function(m) test_ql(
    suppressWarnings(suppressMessages(variants[[m]](draw))), model))
  fits$batch_in_model <- test_ql(draw$counts,
    stats::model.matrix(~ batch + group, draw[c("batch", "group")]))
  # test_ql() takes the coefficient by name, so batch in the model works too.
  for (m in names(fits)) {
    test <- fits[[m]]
    value <- if (planted) c(score_calls(test$p, draw$truth),
      score_fold_change(test$estimate, draw$truth, draw$truth != 0)) else
      c(false_positive_rate = mean(test$p < 0.05),
        score_calls(test$p, draw$truth)["calls"])
    utils::write.table(data.frame(design = name, planted, i, method = m,
      measure = names(value), value = unname(value)), args[1], sep = "\t",
      quote = FALSE, row.names = FALSE, col.names = !file.exists(args[1]),
      append = file.exists(args[1]))
  }
}
d <- utils::read.delim(args[1])
table <- stats::aggregate(value ~ method + measure + planted + design, d, mean)
for (k in seq_len(nrow(table))) {
  mine <- d[d$method == table$method[k] & d$measure == table$measure[k] &
    d$planted == table$planted[k] & d$design == table$design[k], ]
  base <- d[d$method == "current" & d$measure == table$measure[k] &
    d$planted == table$planted[k] & d$design == table$design[k], ]
  delta <- mine$value - base$value[match(mine$i, base$i)]
  cat(sprintf("%-13s %-19s %-14s %8.4f  %+8.4f (%.4f)\n", table$design[k],
    table$measure[k], table$method[k], table$value[k], mean(delta),
    stats::sd(delta) / sqrt(length(delta))))
}
