# The legacy fit takes the dispersions as given, which the new one rescales, and is
# several times faster.
fit_ql_model <- function(dge, design, dispersion, nthreads = 1L) {
  fit <- tryCatch(
    edgeR::glmQLFit(dge, design, dispersion = dispersion, robust = TRUE,
      abundance.trend = TRUE, legacy = TRUE, prior.count = 0,
      nthreads = nthreads),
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
