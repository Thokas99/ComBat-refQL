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
  at <- function(i, j) i + k * (j - 1L)
  every <- seq_len(k)
  limit <- 1e-6 * do.call(pmax, lapply(at(every, every), function(j) a[, j]))
  safe <- rep(k <= 15L, nrow(a))
  # Lists of columns: a sweep updates one triangle and shares it with the other.
  x <- lapply(seq_len(k * k), function(j) a[, j])
  if (k <= 15L) for (j in every) {
    pivot <- x[[at(j, j)]]
    safe <- safe & !is.na(pivot) & pivot > limit
    values <- x[at(every, j)]
    for (second in every[-j]) {
      scaled <- values[[second]] / pivot
      for (first in seq_len(second)) if (first != j) {
        x[[at(first, second)]] <- x[[at(first, second)]] - values[[first]] * scaled
        x[[at(second, first)]] <- x[[at(first, second)]]
      }
      x[[at(j, second)]] <- x[[at(second, j)]] <- scaled
    }
    x[[at(j, j)]] <- -1 / pivot
  }
  out <- -matrix(unlist(x, use.names = FALSE), nrow(a), dimnames = dimnames(a))
  for (g in which(!safe)) out[g, ] <- tryCatch(
    as.vector(solve(matrix(a[g, ], k))),
    error = function(error) NA_real_)
  out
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

# Weighted least-squares fit of `design` to every row of a matrix, as a function of
# that matrix, so that several matrices share one inversion. `rows` selects the
# genes that the rows of that matrix belong to.
gene_fitter <- function(design, w) {
  inverse <- inverse_information(design, w)
  function(y, rows = NULL) {
    if (!is.null(rows)) {
      inverse <- inverse[rows, , drop = FALSE]
      w <- w[rows, , drop = FALSE]
    }
    gene_product(inverse, (w * y) %*% design) %*% t(design)
  }
}

# For every gene, the product of its matrices in `a` and `b`, which are q by q.
gene_matrix_product <- function(a, b, q) {
  out <- matrix(0, nrow(a), q * q)
  for (j in seq_len(q)) for (i in seq_len(q))
    out[, i + q * (j - 1L)] <- rowSums(a[, i + q * (seq_len(q) - 1L), drop = FALSE] *
      b[, seq_len(q) + q * (j - 1L), drop = FALSE])
  out
}

# Eigenvalues and eigenvectors of every gene's symmetric matrix, by cyclic Jacobi
# rotations. Genes with missing values get missing results.
gene_eigen <- function(a, q) {
  at <- function(i, j) i + q * (j - 1L)
  every <- seq_len(q)
  genes <- nrow(a)
  # Lists of columns, so that a rotation copies only the columns it changes.
  a <- lapply(seq_len(q * q), function(j) a[, j])
  vectors <- lapply(as.vector(diag(q)), rep, genes)
  rotate <- function(x, one, two, cosine, sine) {
    for (k in every) {
      first <- x[[one[k]]]
      second <- x[[two[k]]]
      x[[one[k]]] <- cosine * first - sine * second
      x[[two[k]]] <- sine * first + cosine * second
    }
    x
  }
  for (sweep in seq_len(30L)) {
    rotated <- FALSE
    for (i in seq_len(q - 1L)) for (j in i + seq_len(q - i)) {
      off <- a[[at(i, j)]]
      # Entries below rounding error count as zero.
      off[abs(off) <= 1e-14 * sqrt(abs(a[[at(i, i)]] * a[[at(j, j)]]))] <- 0
      if (!any(off != 0, na.rm = TRUE)) next
      rotated <- TRUE
      ratio <- (a[[at(j, j)]] - a[[at(i, i)]]) / (2 * off)
      tangent <- (1 - 2 * (ratio < 0)) / (abs(ratio) + sqrt(ratio^2 + 1))
      tangent[off == 0] <- 0
      cosine <- 1 / sqrt(tangent^2 + 1)
      sine <- tangent * cosine
      a <- rotate(a, at(every, i), at(every, j), cosine, sine)
      a <- rotate(a, at(i, every), at(j, every), cosine, sine)
      vectors <- rotate(vectors, at(every, i), at(every, j), cosine, sine)
    }
    if (!rotated) break
  }
  list(values = matrix(unlist(a[at(every, every)]), genes),
    vectors = matrix(unlist(vectors), genes))
}

# Largest eigenvalue of solve(b, a) for every gene; both are positive definite.
largest_ratio <- function(a, b, q) {
  if (q == 1L) return(a[, 1L] / b[, 1L])
  base <- gene_eigen(b, q)
  flip <- as.vector(t(matrix(seq_len(q * q), q)))
  # root %*% t(root) is the inverse of b.
  root <- base$vectors / sqrt(pmax(base$values, 0))[, rep(seq_len(q), each = q)]
  ratio <- gene_matrix_product(root[, flip], gene_matrix_product(a, root, q), q)
  values <- gene_eigen(ratio, q)$values
  values <- do.call(pmax, lapply(seq_len(q), function(j) values[, j]))
  ifelse(is.finite(values), values, NA_real_)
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
