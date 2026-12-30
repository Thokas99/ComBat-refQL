batch_contrast <- function(design, source, reference) {
  contrast <- stats::setNames(numeric(ncol(design)), colnames(design))
  source_column <- match(paste0("batch", source), names(contrast))
  reference_column <- match(paste0("batch", reference), names(contrast))
  if (!is.na(source_column)) contrast[source_column] <- 1
  if (!is.na(reference_column)) contrast[reference_column] <- -1
  if (is.na(source_column) && is.na(reference_column))
    abort_combatrefql("combatrefql_internal_error",
      "The fitted design does not identify the requested batch contrast.",
      stage = "contrast")
  contrast
}

effective_residual_information <- function(design, batch, fitted = NULL,
                                           dispersion = NULL, weights = NULL) {
  batches <- levels(batch)
  design_hat <- design %*% solve(crossprod(design), t(design))
  design_only <- vapply(batches, function(b)
    sum(1 - diag(design_hat)[batch == b]), numeric(1))
  if (is.null(fitted)) return(data.frame(batch = batches,
    design_residual_information = design_only))

  if (is.null(dim(dispersion))) dispersion <- matrix(dispersion,
    nrow(fitted), ncol(fitted))
  if (is.null(weights)) weights <- matrix(1, nrow(fitted), ncol(fitted))
  info <- matrix(0, nrow(fitted), length(batches),
    dimnames = list(rownames(fitted), batches))
  for (g in seq_len(nrow(fitted))) {
    working <- weights[g, ] * fitted[g, ] /
      (1 + dispersion[g, ] * fitted[g, ])
    root <- sqrt(pmax(working, 0))
    xw <- design * root
    inverse <- tryCatch(solve(crossprod(xw)), error = function(error) NULL)
    if (is.null(inverse)) next
    leverage <- rowSums((xw %*% inverse) * xw)
    info[g, ] <- vapply(batches, function(b)
      sum(1 - leverage[batch == b]), numeric(1))
  }
  info[info < sqrt(.Machine$double.eps)] <- 0
  precision <- ifelse(info > 0, 1 / trigamma(info / 2), 0)
  list(
    design_only = data.frame(batch = batches,
      design_residual_information = design_only),
    weighted = info,
    precision = precision,
    formula = "inverse_trigamma(weighted_residual_information / 2)"
  )
}

contrast_covariance <- function(fit, dispersion, source, reference) {
  contrast <- batch_contrast(fit$design, source, reference)
  if (is.null(dim(dispersion))) dispersion <- matrix(dispersion,
    nrow(fit$fitted.values), ncol(fit$fitted.values))
  prior_weights <- fit$weights
  if (is.null(prior_weights)) prior_weights <- matrix(1,
    nrow(fit$fitted.values), ncol(fit$fitted.values))
  average_ql <- as.numeric(fit$average.ql.dispersion)
  working_dispersion <- dispersion / average_ql
  coefficients <- fit$unshrunk.coefficients %||% fit$coefficients
  raw <- variance <- rep(NA_real_, nrow(fit$fitted.values))
  for (g in seq_len(nrow(fit$fitted.values))) {
    mu <- fit$fitted.values[g, ]
    w <- prior_weights[g, ] * mu / (1 + working_dispersion[g, ] * mu)
    covariance <- try(solve(crossprod(fit$design * sqrt(w))), silent = TRUE)
    if (inherits(covariance, "try-error")) next
    raw[g] <- sum(contrast * coefficients[g, ])
    variance[g] <- fit$s2.post[g] *
      as.numeric(crossprod(contrast, covariance %*% contrast))
  }
  data.frame(gene = rownames(fit$fitted.values), source_batch = source,
    reference_batch = reference, raw_delta = raw,
    ql_variance = variance, ql_se = sqrt(variance),
    stringsAsFactors = FALSE)
}
