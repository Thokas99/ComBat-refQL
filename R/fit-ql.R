fit_ql_model <- function(dge, design, dispersion = NULL) {
  fit <- tryCatch(
    edgeR::glmQLFit(dge, design, dispersion = dispersion, robust = TRUE,
      legacy = FALSE, prior.count = 0, keep.unit.mat = TRUE),
    error = function(error) abort_combatrefql("combatrefql_ql_error",
      sprintf("edgeR v4 quasi-likelihood fitting failed: %s", conditionMessage(error)),
      "*" = "Check replication, design rank, and count scale.", stage = "ql_fit")
  )
  if (any(!is.finite(fit$dispersion)) || any(fit$dispersion < 0)) {
    abort_combatrefql("combatrefql_internal_error",
      "edgeR did not return valid negative-binomial dispersions.", stage = "ql_fit")
  }
  fit
}
