# `use` marks the genes scored, whose truth is known. The median difference is a
# normalisation offset shared by all genes, not a batch-correction error, so it is
# removed.
score_fold_change <- function(estimate, truth, use) {
  difference <- estimate - truth
  difference <- difference - stats::median(difference, na.rm = TRUE)
  c(error = sqrt(mean(difference[use]^2)),
    slope = unname(stats::coef(stats::lm(estimate[use] ~ truth[use]))[2]))
}

score_calls <- function(p, truth) {
  real <- truth != 0
  called <- stats::p.adjust(p, "BH") < 0.05
  by_evidence <- real[order(p)]
  rate <- cumsum(!by_evidence) / seq_along(by_evidence)
  c(fdr = sum(called & !real) / max(1, sum(called)),
    power = if (any(real))
      sum(by_evidence[seq_len(max(0, which(rate <= 0.05)))]) / sum(real) else NA,
    calls = sum(called))
}

# 1 means that the same sample differs as much between sites as within one.
score_batch_left <- function(log, batch, group) {
  distance <- as.matrix(stats::dist(t(log)))^2
  pair <- outer(group, group, "==") & upper.tri(distance)
  same <- outer(batch, batch, "==")
  sqrt(mean(distance[pair & !same]) / mean(distance[pair & same]))
}

log_cpm_tmm <- function(counts)
  edgeR::cpm(edgeR::normLibSizes(edgeR::DGEList(counts), method = "TMMwsp"),
    log = TRUE)

test_trend <- function(log, design) {
  fit <- limma::eBayes(limma::lmFit(log, design), trend = TRUE)
  data.frame(estimate = fit$coefficients[, "group1"], p = fit$p.value[, "group1"])
}

test_ql <- function(counts, design) {
  y <- edgeR::normLibSizes(edgeR::DGEList(counts), method = "TMMwsp")
  test <- edgeR::glmQLFTest(edgeR::glmQLFit(y, design), coef = "group1")
  data.frame(estimate = test$table$logFC, p = test$table$PValue)
}

# One row per measure. `output` is what a method returned for `draw`.
score_output <- function(output, draw) {
  design <- stats::model.matrix(~ group, draw["group"])
  if (!is.null(output$model)) design <- output$model
  log <- if (is.null(output$log)) log_cpm_tmm(output$counts) else output$log
  tests <- list(trend = test_trend(log, design))
  if (!is.null(output$counts))
    tests$ql <- test_ql(output$counts, design)
  use <- rowMeans(draw$counts) >= 10 & (draw$test == "mixture" | draw$truth != 0) &
    !is.na(draw$truth)
  rows <- lapply(names(tests), function(analysis) {
    test <- tests[[analysis]]
    if (anyNA(test)) stop("the group effect cannot be estimated")
    value <- c(
      if (draw$test != "noise") score_fold_change(test$estimate, draw$truth, use),
      if (draw$test != "mixture") score_calls(test$p, draw$truth),
      if (draw$test == "mixture" && is.null(output$model) && analysis == "trend")
        c(batch_left = score_batch_left(log, draw$batch, draw$group)))
    data.frame(analysis, measure = names(value), value = unname(value))
  })
  do.call(rbind, rows)
}
