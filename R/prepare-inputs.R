prepare_inputs <- function(counts, batch, group, covariates,
                           fractional_counts) {
  if (is.data.frame(counts)) counts <- as.matrix(counts)
  if (!is.matrix(counts) || !is.numeric(counts)) {
    input_error("{.arg counts} must be a numeric matrix of raw counts.",
                "*" = "Supply untransformed gene-by-sample counts.")
  }
  if (!length(counts) || any(dim(counts) == 0L)) input_error("{.arg counts} must not be empty.")
  if (anyNA(counts) || any(!is.finite(counts))) input_error("{.arg counts} contains missing or infinite values.")
  if (any(counts < 0)) input_error("{.arg counts} contains negative values.")
  validate_ids(rownames(counts), "gene", "rownames(counts)")
  validate_ids(colnames(counts), "sample", "colnames(counts)")
  if (any(colSums(counts) == 0)) input_error("{.arg counts} contains an all-zero sample.")

  delta <- round(counts) - counts
  fractional <- abs(delta) > sqrt(.Machine$double.eps)
  n_fractional <- sum(fractional)
  if (n_fractional && fractional_counts == "error") {
    input_error(cli::pluralize(
      "{{.arg counts}} contains {n_fractional} fractional value{?s}."),
                "*" = "Use {.code fractional_counts = \"round\"} to audit and round them.",
                affected_values = n_fractional)
  }
  library_sizes <- colSums(counts)
  equal_library_sizes <- length(library_sizes) > 1L && mean(library_sizes) > 0 &&
    (max(library_sizes) - min(library_sizes)) / mean(library_sizes) < 1e-6
  dense_small_expression <- max(counts) < 100 && mean(counts == 0) < 0.01
  if (n_fractional && mean(fractional) > 0.9 &&
      (equal_library_sizes || dense_small_expression)) {
    input_error("{.arg counts} appears to be normalized expression rather than raw counts.",
                "*" = "Supply untransformed read counts; TPM, CPM, and log-expression are unsupported.")
  }
  affected_genes <- if (n_fractional) sum(rowSums(fractional) > 0) else 0L
  action <- data.frame(
    stage = "preparation", action = "fractional_rounding",
    severity = if (n_fractional) "info" else "none", lossy = n_fractional > 0,
    affected_values = n_fractional,
    affected_genes = affected_genes,
    maximum_absolute_change = if (n_fractional) max(abs(delta[fractional])) else 0,
    total_count_change = if (n_fractional) sum(delta[fractional]) else 0,
    message = if (n_fractional) as.character(cli::pluralize(
      "Rounded {n_fractional} fractional value{?s} in {affected_genes} gene{?s}")) else
      "No fractional values detected",
    stringsAsFactors = FALSE
  )
  counts <- round(counts)
  if (any(colSums(counts) == 0)) input_error("{.arg counts} contains a sample that is all zero after rounding.")
  storage.mode(counts) <- "double"

  batch <- align_vector(batch, counts, "batch", required = TRUE)
  if (anyNA(batch) || any(batch == "")) input_error("{.arg batch} contains missing or empty values.")
  unused <- unused_levels("batch", batch)
  batch <- factor(batch)
  if (nlevels(batch) < 2L) input_error("{.arg batch} must contain at least two batches.")
  batch_sizes <- table(batch)
  group <- align_vector(group, counts, "group", required = FALSE)
  if (!is.null(group)) {
    if (anyNA(group) || any(group == "")) input_error("{.arg group} contains missing or empty values.")
    unused <- c(unused, unused_levels("group", group))
    group <- factor(group)
  }
  covariates <- align_covariates(covariates, counts)
  reserved <- intersect(names(covariates), c("batch", if (!is.null(group)) "group"))
  if (length(reserved) || anyDuplicated(names(covariates)))
    input_error("{.arg covariates} must have unique column names other than those of the model terms {.val batch} and {.val group}.",
      "*" = "Rename the column, or remove it if it repeats {.arg batch} or {.arg group}.")
  constant <- character()
  if (!is.null(group)) {
    if (length(unique(group)) < 2L) {
      constant <- c(constant, "group")
      group <- NULL
    }
  }
  if (!is.null(covariates)) {
    constant_covariates <- names(covariates)[vapply(covariates,
      constant_term, logical(1))]
    constant <- c(constant, constant_covariates)
    covariates <- covariates[setdiff(names(covariates), constant_covariates)]
    if (!ncol(covariates)) covariates <- NULL
  }
  if (!is.null(covariates)) for (name in names(covariates)) {
    if (is.character(covariates[[name]])) covariates[[name]] <- factor(covariates[[name]])
    if (is.factor(covariates[[name]])) {
      unused <- c(unused, unused_levels(name, covariates[[name]]))
      covariates[[name]] <- droplevels(covariates[[name]])
    } else if (!is.logical(covariates[[name]])) {
      # Batch contrasts do not depend on the origin or unit of a covariate, but
      # the numerical solutions do.
      x <- covariates[[name]]
      if (is.complex(x)) input_error(sprintf(
        "Covariate %s must not be complex.", literal(name)))
      value <- if (is.matrix(x)) unclass(x) else as.numeric(x)
      if (any(!is.finite(value))) input_error(sprintf(
        "Covariate %s contains infinite values.", literal(name)))
      if (is.matrix(x)) value[] <- apply(value, 2L, standardise) else
        value <- standardise(value)
      covariates[[name]] <- value
    }
  }
  med_library <- stats::median(library_sizes)
  library_ratio <- library_sizes / med_library
  input <- data.frame(
    genes = nrow(counts), samples = ncol(counts), batches = nlevels(batch),
    batch_sizes = paste(names(batch_sizes), as.integer(batch_sizes), sep = "=", collapse = ", "),
    batch_size_ratio = max(batch_sizes) / min(batch_sizes),
    highly_unequal_batches = max(batch_sizes) / min(batch_sizes) >= 4,
    library_size_min_ratio = min(library_ratio),
    library_size_max_ratio = max(library_ratio),
    library_size_outliers = sum(library_ratio < 0.25 | library_ratio > 4),
    unused_factor_levels = paste(unused, collapse = ","),
    constant_terms_dropped = paste(constant, collapse = ","),
    stringsAsFactors = FALSE)
  list(counts = counts, batch = batch, group = group, covariates = covariates,
       input_actions = action, input = input)
}

check_reference <- function(reference, batch) {
  if (is.null(reference)) return(NULL)
  if (length(reference) != 1L || is.na(reference) || !as.character(reference) %in% levels(batch)) {
    abort_combatrefql("combatrefql_reference_error",
      "{.arg reference} must name exactly one observed batch.",
      "*" = sprintf("Choose one of: %s.", literal(paste(levels(batch), collapse = ", "))),
      stage = "reference", batch = reference)
  }
  as.character(reference)
}

# TRUE when `x` is one positive integer value.
positive_integer <- function(x) is.numeric(x) && length(x) == 1L &&
  is.finite(x) && x >= 1 && x <= .Machine$integer.max && x == round(x)

# sprintf() gives nothing, not "name:", when no level is unused.
unused_levels <- function(name, x)
  sprintf("%s:%s", name, setdiff(levels(x), as.character(x)))

constant_term <- function(x) {
  if (length(unique(x)) < 2L) return(TRUE)
  # A spread of a few ulps is rounding noise that scaling would blow up.
  is.numeric(x) && !is.matrix(x) && all(is.finite(x)) &&
    diff(range(x)) <= 8 * .Machine$double.eps * max(abs(x))
}

standardise <- function(x) {
  # Dividing by the largest value first keeps sd() from overflowing.
  x <- x / max(abs(x), .Machine$double.xmin)
  x <- x - mean(x)
  spread <- stats::sd(x)
  if (spread > 0) x / spread else x
}

validate_ids <- function(x, type, location) {
  if (is.null(x) || anyNA(x) || any(x == "") || anyDuplicated(x)) {
    input_error(sprintf("{.code %s} must contain unique, non-missing %s names.", location, type))
  }
}

align_vector <- function(x, counts, name, required) {
  if (is.null(x)) {
    if (required) input_error(sprintf("{.arg %s} must not be NULL.", name))
    return(NULL)
  }
  table <- is.matrix(x) || is.data.frame(x)
  if (table || length(x) != ncol(counts)) {
    # The values of a table cannot be counted against the samples.
    found <- if (!table) cli::pluralize(
      ", but it has {length(x)} value{?s} for {ncol(counts)} sample{?s}")
    abort_combatrefql("combatrefql_alignment_error",
      sprintf("{.arg %s} must be a vector with one value per sample%s.",
        name, paste0(found, collapse = "")),
      "*" = "Align it to {.code colnames(counts)}.", stage = "alignment")
  }
  nm <- names(x)
  if (!is.null(nm)) {
    if (anyNA(nm) || any(nm == "") || anyDuplicated(nm) || !setequal(nm, colnames(counts))) {
      abort_combatrefql("combatrefql_alignment_error",
        sprintf("The names of {.arg %s} do not match {.code colnames(counts)}.", name),
        "*" = "Use the same sample identifiers; order may differ.", stage = "alignment")
    }
    x <- x[match(colnames(counts), nm)]
  }
  unname(x)
}

align_covariates <- function(x, counts) {
  if (is.null(x)) return(NULL)
  if (!is.data.frame(x) && !is.matrix(x)) input_error("{.arg covariates} must be a data frame or matrix.")
  x <- as.data.frame(x, check.names = FALSE)
  if (.row_names_info(x) < 0) input_error("{.arg covariates} must have row names equal to {.code colnames(counts)}.")
  if (nrow(x) != ncol(counts) || anyNA(x)) input_error("{.arg covariates} must have one complete row per sample.")
  if (!is.null(rownames(x))) {
    if (anyDuplicated(rownames(x)) || !setequal(rownames(x), colnames(counts))) {
      abort_combatrefql("combatrefql_alignment_error", "The row names of {.arg covariates} do not match {.code colnames(counts)}.", stage = "alignment")
    }
    x <- x[match(colnames(counts), rownames(x)), , drop = FALSE]
  }
  x
}

normalize_counts <- function(counts)
  edgeR::normLibSizes(edgeR::DGEList(counts), method = "TMMwsp")

assess_support <- function(counts, batch) {
  supported <- Reduce(`&`, lapply(levels(batch), function(value) {
    rowSums(counts[, batch == value, drop = FALSE]) > 0
  }))
  if (sum(supported) < 2L) {
    abort_combatrefql("combatrefql_ql_error",
      "Fewer than two genes have count support in every batch.",
      stage = "ql_fit", affected_genes = sum(supported))
  }
  supported
}
