# Idea: never map a gene below `floor` counts. A count matrix is a discrete
# channel: a correction that sends a batch's mean far below one count erases that
# batch's signal. So the downward part of each batch effect is capped at
# log(mean fitted count of the batch / floor).
floor_model <- function(model, floor) {
  batch <- model$prepared$batch
  sources <- setdiff(levels(batch), model$reference)
  mu <- model$fit$fitted.values
  limit <- vapply(sources, function(b)
    log(pmax(rowMeans(mu[, batch == b, drop = FALSE]) / floor, 1)),
    numeric(nrow(mu)))
  model$contrasts$posterior_delta <-
    pmin(model$contrasts$posterior_delta, as.vector(limit))
  model
}
