# Self-check on made-up data: a perfect method must score near-perfectly and one
# that erases every difference must fail.
run_check <- function() {
  set.seed(1)
  genes <- 2000
  group <- factor(rep(c("1", "2"), 9), c("2", "1"))
  batch <- factor(rep(1:3, each = 6))
  truth <- numeric(genes)
  truth[1:200] <- rep(c(-1, 1), 100)
  level <- stats::rlnorm(genes, 7, 0.5)
  make <- function(effect, truth) matrix(stats::rnbinom(genes * 18, size = 100,
    mu = level * 2^(outer(truth, group == "1") + effect[, batch])), genes)
  none <- matrix(0, genes, 3)
  draw <- list(test = "planted", batch = batch, group = group, truth = truth,
    counts = make(matrix(stats::rnorm(genes * 3), genes), truth))
  measure <- function(counts) {
    s <- score_output(list(counts = counts), draw)
    s <- s[s$analysis == "trend", ]
    stats::setNames(s$value, s$measure)
  }
  perfect <- measure(make(none, truth))
  erased <- measure(make(none, 0 * truth))
  stopifnot(
    perfect["error"] < 0.15, abs(perfect["slope"] - 1) < 0.05,
    perfect["power"] > 0.95, perfect["fdr"] < 0.1,
    abs(erased["slope"]) < 0.1, erased["power"] < 0.1, erased["error"] > 0.9,
    score_fold_change(truth + 0.7, truth, truth != 0)["error"] < 1e-12,
    score_calls(rep(1, genes), truth)["fdr"] == 0,
    score_batch_left(log2(make(none, truth)), batch, group) < 1.1,
    score_batch_left(log2(draw$counts), batch, group) > 2)
  message("self-check passed")
}
