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
#'   the covariates without `group`. A group that matches batch exactly is
#'   an error; strong overlap gives a warning.
#' @param covariates Optional sample-by-covariate data frame or matrix. Its row
#'   names must equal `colnames(counts)`; rows are reordered to match. Constant
#'   columns are recorded and omitted. Columns that repeat other group or
#'   covariate terms are dropped with a warning; confounding with batch is an
#'   error. Numeric columns are centred and scaled, which does not affect the
#'   adjustment. Columns named `batch`, or `group` when `group` is given, are
#'   errors.
#' @param reference Optional reference batch. When `NULL`, the least variable
#'   batch is chosen.
#' @param fractional_counts Round fractional counts and record it, or stop with an error.
#' @param verbose Logical. If `TRUE`, show each step with its run time, and what
#'   to look at in the result. Warnings and errors are not suppressed when `FALSE`.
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
  if (verbose) cli::cli_h1("ComBat-refQL")
  # Each step shows while it runs, and is replaced by its result. Logs, which cannot
  # replace a line, get only the result.
  live <- verbose && cli::is_dynamic_tty()
  begin <- function(message) if (live)
    cli::cli_process_start(message, .envir = parent.frame())
  end <- function(message, timings) if (verbose) {
    message <- sprintf("%s {.timestamp %.1fs}", message, sum(timings$seconds))
    if (live) cli::cli_process_done(msg_done = message, .envir = parent.frame()) else
      cli::cli_alert_success(message, .envir = parent.frame())
  }

  begin("Checking the counts")
  prepared <- combat_prepare(counts, batch, group, covariates,
    match.arg(fractional_counts))
  batches <- nlevels(prepared$batch)
  end("Checked {nrow(counts)} genes in {ncol(counts)} samples from {batches} batches",
    prepared$timings)

  begin("Estimating batch effects")
  model <- combat_fit(prepared, reference, nthreads)
  choice <- reference_choice(model$reference_selection)
  end("Estimated batch effects, reference {model$reference} ({choice})",
    model$timings[-seq_len(nrow(prepared$timings)), ])

  begin("Adjusting the counts")
  result <- combat_adjust(model)
  result@call <- call
  outcomes <- result@diagnostics$outcomes
  genes <- stats::setNames(outcomes$genes, outcomes$outcome)
  timings <- result@diagnostics$timing
  end("Adjusted {genes[['adjusted']]} gene{?s} in {batches - 1L} batch{?es}",
    timings[timings$stage %in% c("mapping", "diagnostics"), ])
  if (verbose) report_notes(prepared$input_actions, genes[["unsupported"]],
    sum(result@diagnostics$correction_confidence$confidence_label == "low"))
  result
}

reference_choice <- function(selection)
  if (selection == "automatic") "least variable" else "your choice"

# What the user may want to look at after a run.
report_notes <- function(actions, unsupported, low) {
  for (message in actions$message[actions$lossy]) cli::cli_alert_info("{message}")
  if (unsupported) cli::cli_alert_info(
    "{unsupported} gene{?s} kept {?its/their} original counts: no counts in some batch")
  if (low) cli::cli_alert_warning(
    "{low} correction{?s} {?has/have} low confidence, see {.code autoplot(type = \"corrections\")}")
}
