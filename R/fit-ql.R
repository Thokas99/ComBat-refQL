# `moderate = FALSE` skips the QL dispersion moderation when only the fitted
# means and the NB dispersion are needed; it changes neither.
fit_ql_model <- function(dge, design, dispersion = NULL, nthreads = 1L,
                         moderate = TRUE) {
  fit <- tryCatch(
    edgeR::glmQLFit(dge, design, dispersion = dispersion, robust = moderate,
      abundance.trend = moderate, legacy = FALSE, nthreads = nthreads),
    error = function(error) abort_combatrefql("combatrefql_ql_error",
      sprintf("edgeR quasi-likelihood fitting failed: %s", conditionMessage(error)),
      "*" = "Check replication, design rank, and count scale.", stage = "ql_fit")
  )
  if (any(!is.finite(fit$dispersion)) || any(fit$dispersion < 0)) {
    abort_combatrefql("combatrefql_internal_error",
      "edgeR did not return valid negative-binomial dispersions.", stage = "ql_fit")
  }
  fit
}
