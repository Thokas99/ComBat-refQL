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

# crossprod(design * sqrt(w[g, ])) for every gene g.
gene_information <- function(design, w) w %*% design_products(design)

# Inverse of every gene's matrix, by symmetric sweeps. Genes that are not safely
# positive definite go through solve(), as do all genes of designs too wide for
# sweeps to be faster. Rows of singular genes are NA.
invert_information <- function(a) {
  k <- as.integer(round(sqrt(ncol(a))))
  original <- a
  row <- rep(seq_len(k), k)
  column <- rep(seq_len(k), each = k)
  limit <- 1e-6 * do.call(pmax, lapply(which(row == column),
    function(j) a[, j]))
  safe <- rep(k <= 15L, nrow(a))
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
    as.vector(solve(matrix(original[g, ], k))),
    error = function(error) NA_real_)
  a
}

inverse_information <- function(design, w)
  invert_information(gene_information(design, w))

# The matrix in row g of `a` times the vector in row g of `x`.
gene_product <- function(a, x) {
  k <- ncol(x)
  matrix(vapply(seq_len(k), function(i)
    rowSums(a[, i + k * (seq_len(k) - 1L), drop = FALSE] * x),
    numeric(nrow(x))), nrow(x))
}

# What `design` leaves of every row of `y`, by weighted least squares.
gene_residuals <- function(design, w, y) {
  coefficients <- gene_product(inverse_information(design, w), (w * y) %*% design)
  y - coefficients %*% t(design)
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
    precision = precision
  )
}

working_weights <- function(fit, dispersion) {
  mu <- fit$fitted.values
  if (is.null(dim(dispersion))) dispersion <- matrix(dispersion,
    nrow(mu), ncol(mu))
  prior_weights <- if (is.null(fit$weights)) 1 else as.matrix(fit$weights)
  # A group without counts would leave its genes without any information.
  pmax(prior_weights * mu /
    (1 + dispersion / as.numeric(fit$average.ql.dispersion) * mu), 1e-4)
}

contrast_covariance <- function(fit, dispersion, source, reference) {
  contrast <- batch_contrast(fit$design, source, reference)
  mu <- fit$fitted.values
  working <- working_weights(fit, dispersion)
  # edgeR's own coefficients are infinite for a group without counts. These are
  # finite, and such a group has next to no weight in them.
  linear <- working * (log(pmax(mu, 1e-4)) -
    as.matrix(edgeR::expandAsMatrix(fit$offset, dim(mu))))
  contrast_products <- as.vector(tcrossprod(contrast))
  both <- by_gene_chunk(nrow(mu), length(contrast_products), function(genes) {
    inverse <- inverse_information(fit$design, working[genes, , drop = FALSE])
    cbind(gene_product(inverse, linear[genes, , drop = FALSE] %*% fit$design) %*%
      contrast, inverse %*% contrast_products)
  })
  raw <- both[, 1L]
  scale <- both[, 2L]
  raw[is.na(scale)] <- NA_real_
  variance <- fit$s2.post * scale
  data.frame(gene = rownames(fit$fitted.values), source_batch = source,
    reference_batch = reference, raw_delta = raw,
    ql_variance = variance, ql_se = sqrt(variance),
    stringsAsFactors = FALSE)
}
