#' Adjust counts to a reference batch
#'
#' Estimates batch effects with edgeR quasi-likelihood models, moderates them
#' with empirical Bayes, and removes them from the counts of the other batches.
#' Their uncertainty is added to the spread of those counts, so that a later
#' analysis without batch is not overconfident. Counts of the reference batch are
#' returned unchanged.
#'
#' This runs [combat_prepare()], [combat_fit()] and [combat_adjust()] in one call.
#'
#' @param counts Numeric raw-count matrix with genes in rows and samples in columns.
#' @param batch Batch vector with one value per sample. A vector named with the
#'   sample identifiers is reordered to match `colnames(counts)`; an unnamed
#'   vector must follow column order.
#' @param group Optional biological group vector to preserve, aligned like
#'   `batch`. The added spread is matched to comparisons of these groups, or of
#'   the covariates without `group`. Exact batch/group aliasing is an error; strong association is
#'   reported as a warning.
#' @param covariates Optional sample-by-covariate data frame or matrix. Its row
#'   names must equal `colnames(counts)`; rows are reordered to match. Constant
#'   columns are recorded and omitted. Columns that repeat other group or
#'   covariate terms are dropped with a warning; confounding with batch is an
#'   error. Numeric columns are centred and scaled, which does not affect the
#'   adjustment. Columns named `batch`, or `group` when `group` is given, are
#'   errors.
#' @param reference Optional reference batch. When `NULL`, the minimum-dispersion
#'   batch is selected from biologically adjusted within-batch QL fits.
#' @param fractional_counts Round with an audit record, or reject fractional values.
#' @param verbose Logical. If `TRUE`, print concise progress, outcome, and
#'   runtime messages. Warnings and errors are not suppressed when `FALSE`.
#' @param nthreads Positive number of threads for the edgeR quasi-likelihood
#'   fits only. Results do not depend on it. All other stages run serially.
#'   edgeR caps the count at the OpenMP maximum, so with `OMP_NUM_THREADS=1`
#'   the fits stay on one thread. After a call with more than one thread, a
#'   forked worker (for example from `parallel::mclapply()`) that also uses more
#'   than one thread can hang, so use `nthreads = 1` in forked workers.
#' @return A validated [CombatRefQLFit] object with adjusted counts and structured
#'   input, batch-quality, and correction-confidence diagnostics.
#' @examples
#' set.seed(1)
#' batch <- factor(rep(c("reference", "study"), each = 6))
#' group <- factor(rep(c("control", "treated"), 6))
#' counts <- matrix(rnbinom(1200, mu = 40, size = 8), nrow = 100)
#' rownames(counts) <- paste0("gene", seq_len(nrow(counts)))
#' colnames(counts) <- paste0("sample", seq_len(ncol(counts)))
#' counts[, batch == "study"] <- counts[, batch == "study"] * 2
#'
#' fit <- combat_ref_ql(counts, batch, group, reference = "reference")
#' fit
#' summary(fit)
#' corrected <- fit@counts
#' @export
combat_ref_ql <- function(counts, batch, group = NULL, covariates = NULL,
                          reference = NULL,
                          fractional_counts = c("round", "error"),
                          verbose = TRUE, nthreads = 1L) {
  call <- match.call()
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose))
    input_error("{.arg verbose} must be {.val TRUE} or {.val FALSE}.")
  check_nthreads(nthreads)
  reporter <- new_reporter(verbose)
  reporter$start()

  prepared <- combat_prepare(counts, batch, group, covariates,
    match.arg(fractional_counts))
  if (prepared$input_actions$affected_values[[1L]])
    reporter$info(prepared$input_actions$message[[1L]])
  reporter$success(sprintf("Prepared %s genes \u00d7 %s samples",
    nrow(prepared$counts), ncol(prepared$counts)))

  model <- combat_fit(prepared, reference, nthreads)
  reporter$success(sprintf("Reference: %s%s", literal(model$reference),
    if (is.null(reference)) "" else " (explicit)"))
  reporter$success("Model fitted")

  result <- combat_adjust(model)
  result@call <- call
  outcomes <- stats::setNames(result@diagnostics$outcomes$genes,
    result@diagnostics$outcomes$outcome)
  reporter$outcome(outcomes[["adjusted"]], outcomes[["unsupported"]],
    outcomes[["failed"]])
  timings <- result@diagnostics$timing
  reporter$finish(timings$seconds[timings$stage == "total"])
  result
}
