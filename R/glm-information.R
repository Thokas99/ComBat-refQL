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

# Column (i, j) of every genes-by-k^2 matrix below holds element [i, j] of one
# k-by-k matrix per gene, so genes are processed together instead of in a loop.
design_products <- function(design) {
  k <- ncol(design)
  design[, rep(seq_len(k), k), drop = FALSE] *
    design[, rep(seq_len(k), each = k), drop = FALSE]
}

# Bounds the memory of the genes-by-k^2 matrices for wide designs.
by_gene_chunk <- function(genes, columns, compute) {
  size <- max(1, floor(5e6 / columns))
  do.call(rbind, unname(lapply(split(seq_len(genes),
    ceiling(seq_len(genes) / size)), function(index) {
      value <- compute(index)
      matrix(value, length(index))
    })))
}

# Inverse of crossprod(design * sqrt(w[g, ])) for every gene g, by symmetric
# sweeps. Genes that are not safely positive definite go through solve(), as do
# all genes of designs too wide for sweeps to be faster. Rows of singular genes
# are NA.
inverse_information <- function(design, w) {
  k <- ncol(design)
  row <- rep(seq_len(k), k)
  column <- rep(seq_len(k), each = k)
  a <- w %*% design_products(design)
  limit <- 1e-6 * do.call(pmax, lapply(which(row == column),
    function(j) a[, j]))
  safe <- rep(k <= 15L, nrow(w))
  if (k <= 15L) for (j in seq_len(k)) {
    pivot <- a[, row == j & column == j]
    safe <- safe & !is.na(pivot) & pivot > limit
    values <- a[, column == j, drop = FALSE]
    a <- a - values[, row, drop = FALSE] * values[, column, drop = FALSE] / pivot
    a[, column == j] <- a[, row == j] <- values / pivot
    a[, row == j & column == j] <- -1 / pivot
  }
  a <- -a
  for (g in which(!safe)) a[g, ] <- tryCatch(
    as.vector(solve(crossprod(design * sqrt(w[g, ])))),
    error = function(error) NA_real_)
  a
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
  working <- pmax(as.matrix(weights) * fitted / (1 + dispersion * fitted), 0)
  products <- design_products(design)
  info <- by_gene_chunk(nrow(fitted), ncol(products), function(genes) {
    w <- working[genes, , drop = FALSE]
    inverse <- inverse_information(design, w)
    vapply(batches, function(b) {
      in_batch <- batch == b
      sum(in_batch) - rowSums(inverse * (w[, in_batch, drop = FALSE] %*%
        products[in_batch, , drop = FALSE]))
    }, numeric(length(genes)))
  })
  dimnames(info) <- list(rownames(fitted), batches)
  info[is.na(info)] <- 0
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
  mu <- fit$fitted.values
  working <- as.matrix(prior_weights) * mu / (1 + working_dispersion * mu)
  contrast_products <- as.vector(tcrossprod(contrast))
  scale <- by_gene_chunk(nrow(mu), length(contrast_products), function(genes)
    inverse_information(fit$design, working[genes, , drop = FALSE]) %*%
      contrast_products)
  raw <- as.vector(coefficients %*% contrast)
  raw[is.na(scale)] <- NA_real_
  variance <- fit$s2.post * as.vector(scale)
  data.frame(gene = rownames(fit$fitted.values), source_batch = source,
    reference_batch = reference, raw_delta = raw,
    ql_variance = variance, ql_se = sqrt(variance),
    stringsAsFactors = FALSE)
}
