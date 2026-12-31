#' Adjust counts to a reference batch
#'
#' Estimates batch effects with edgeR quasi-likelihood models, moderates them
#' with empirical Bayes, and maps the counts of the other batches to the scale of
#' the reference batch. Counts of the reference batch are returned unchanged.
#'
#' @param counts Numeric raw-count matrix with genes in rows and samples in columns.
#' @param batch Batch vector with one value per sample. A vector named with the
#'   sample identifiers is reordered to match `colnames(counts)`; an unnamed
#'   vector must follow column order.
#' @param group Optional biological group vector to preserve, aligned like
#'   `batch`. Exact batch/group aliasing is an error; strong association is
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
#' @param chunk_size Positive number of genes transported per chunk.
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
                          fractional_counts = c("round", "error"), chunk_size = 5000L,
                          verbose = TRUE, nthreads = 1L) {
  call <- match.call()
  fractional_counts <- match.arg(fractional_counts)
  if (length(chunk_size) != 1L || is.na(chunk_size) || chunk_size < 1 ||
      chunk_size != as.integer(chunk_size))
    input_error("{.arg chunk_size} must be one positive integer.")
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose))
    input_error("{.arg verbose} must be {.val TRUE} or {.val FALSE}.")
  if (!is.numeric(nthreads) || length(nthreads) != 1L || !is.finite(nthreads) ||
      nthreads < 1 || nthreads > .Machine$integer.max ||
      nthreads != round(nthreads))
    input_error("{.arg nthreads} must be one positive integer.")
  chunk_size <- as.integer(chunk_size)
  nthreads <- as.integer(nthreads)
  reporter <- new_reporter(verbose)
  reporter$start()
  timer <- new_timer()
  prepared <- timer$run("preparation",
    prepare_inputs(counts, batch, group, covariates, reference, fractional_counts))
  if (prepared$input_actions$affected_values[[1L]])
    reporter$info(prepared$input_actions$message[[1L]])
  reporter$success(sprintf("Prepared %s genes \u00d7 %s samples",
    nrow(prepared$counts), ncol(prepared$counts)))

  dge <- timer$run("normalization", normalize_counts(prepared, "TMMwsp"))

  design <- build_design(prepared$batch, prepared$group, prepared$covariates)
  for (message in design$warnings$message) warn_combatrefql(
    "combatrefql_design_warning", message, stage = "design",
    maximum_entanglement = design$maximum_entanglement)
  keep <- assess_support(prepared$counts, prepared$batch)
  selected <- timer$run("reference", select_reference(dge, prepared$batch,
    prepared$group, prepared$covariates, prepared$reference, nthreads))
  reference_label <- if (is.null(prepared$reference)) selected$reference else
    sprintf("%s (explicit)", selected$reference)
  reporter$success(sprintf("Reference: %s", reference_label))

  preliminary <- timer$run("preliminary_ql_fit", {
    supported <- dge[keep, , keep.lib.sizes = TRUE]
    fit_ql_model(supported, design$matrix, nthreads = nthreads,
      moderate = FALSE)
  })

  dispersion <- timer$run("dispersion", {
    preliminary_phi <- matrix(as.numeric(preliminary$dispersion), sum(keep),
      ncol(prepared$counts))
    information <- effective_residual_information(design$matrix, prepared$batch,
      preliminary$fitted.values, preliminary_phi, preliminary$weights)
    estimate_batch_dispersion(supported, prepared$batch, selected$reference,
      estimate_gene_dispersion(supported, design$matrix),
      preliminary$fitted.values, information)
  })

  fit <- timer$run("final_ql_fit",
    fit_ql_model(supported, design$matrix, dispersion$dispersion, nthreads))

  shrinkage <- timer$run("contrast_moderation", shrink_batch_effects(fit,
    dispersion$dispersion, prepared$batch, selected$reference))
  reporter$success("Model fitted")

  transported <- timer$run("mapping", transport_counts(prepared$counts, keep,
    prepared$batch, selected$reference, fit, shrinkage, dispersion,
    chunk_size))
  tables <- timer$run("diagnostics", make_result_tables(prepared, selected,
    shrinkage, dispersion, transported, keep))
  timings <- timer$table()
  built <- build_combatrefql_result(prepared, dge, design, selected, fit,
    shrinkage, dispersion, transported, tables, timings, call, "TMMwsp",
    chunk_size)
  if (nrow(built$warnings)) reporter$warning(built$warnings$message[[1L]])
  outcomes <- stats::setNames(built$result@diagnostics$outcomes$genes,
    built$result@diagnostics$outcomes$outcome)
  reporter$outcome(outcomes[["adjusted"]], outcomes[["unsupported"]],
    outcomes[["failed"]])
  reporter$finish(timings$seconds[timings$stage == "total"])
  built$result
}
