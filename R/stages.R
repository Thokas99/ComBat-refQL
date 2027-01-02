#' Run the adjustment one stage at a time
#'
#' [combat_ref_ql()] runs these three stages in one call and gives the same
#' result. Use them to inspect the model before adjusting, to try another
#' reference without preparing the data again, or to supply your own batch
#' effects.
#'
#' * `combat_prepare()` checks the input, normalises it and builds the design.
#' * `combat_fit()` chooses the reference and estimates the batch effects.
#' * `combat_adjust()` removes the batch effects from the counts.
#'
#' @inheritParams combat_ref_ql
#' @param prepared The value of `combat_prepare()`.
#' @param model The value of `combat_fit()`. To use your own batch effects,
#'   change `model$contrasts$posterior_delta` (natural-log scale). The order of
#'   the rows and the other columns must stay as they are. Confidence scores keep
#'   describing the estimated effects.
#' @return
#' * `combat_prepare()`: a list with, among others, `counts`, `design` and
#'   `keep` (genes counted in every batch, the ones that can be adjusted).
#' * `combat_fit()`: a list with, among others, `reference`, `batches` (the
#'   reference scores), `contrasts` (one batch effect per gene and source batch)
#'   and `uncertainty` (per gene, how much more uncertain the protected
#'   comparisons are than an analysis without batch would assume).
#' * `combat_adjust()`: a [CombatRefQLFit] object.
#' @examples
#' set.seed(1)
#' batch <- rep(c("A", "B"), each = 6)
#' counts <- matrix(rnbinom(1200, mu = 40, size = 8), nrow = 100,
#'   dimnames = list(paste0("gene", 1:100), paste0("sample", 1:12)))
#'
#' prepared <- combat_prepare(counts, batch)
#' model <- combat_fit(prepared)
#' model$batches[c("batch", "reference_score", "selected")]
#' fit <- combat_adjust(model)
#'
#' # The same data with another reference
#' other <- combat_adjust(combat_fit(prepared, reference = "B"))
#' @name stages
NULL

#' @rdname stages
#' @export
combat_prepare <- function(counts, batch, group = NULL, covariates = NULL,
                           fractional_counts = c("round", "error"),
                           verbose = TRUE) {
  fractional_counts <- match.arg(fractional_counts)
  check_verbose(verbose)
  if (verbose) title_rule("ComBat-refQL", input_size(counts, batch))
  timer <- new_timer(verbose)
  prepared <- timer$run("preparation",
    prepare_inputs(counts, batch, group, covariates, fractional_counts),
    "Checking the counts", function(x) "Checked the counts")
  prepared$dge <- timer$run("normalization", normalize_counts(prepared$counts),
    "Normalising the library sizes", function(x) "Normalised the library sizes")
  prepared$design <- build_design(prepared$batch, prepared$group,
    prepared$covariates)
  raise_warnings(prepared$design$warnings,
    maximum_entanglement = prepared$design$maximum_entanglement)
  prepared$keep <- assess_support(prepared$counts, prepared$batch)
  prepared$timings <- timer$table()
  structure(prepared, class = "combat_prepared")
}

#' @rdname stages
#' @export
combat_fit <- function(prepared, reference = NULL, nthreads = 1L, verbose = TRUE) {
  if (!inherits(prepared, "combat_prepared"))
    input_error("{.arg prepared} must come from {.fn combat_prepare}.")
  check_nthreads(nthreads)
  check_verbose(verbose)
  reference <- check_reference(reference, prepared$batch)
  batch <- prepared$batch
  design <- prepared$design$matrix
  selection <- if (is.null(reference)) "automatic" else "explicit"
  timer <- new_timer(verbose)
  selected <- timer$run("reference", select_reference(prepared$dge, batch,
    prepared$group, prepared$covariates, reference, nthreads),
    "Choosing the reference", function(x) cli::format_inline(
      "Chose the reference: batch {.strong {short_name(x$reference)}} ",
      "({reference_choice(selection)})"))

  supported <- prepared$dge[prepared$keep, , keep.lib.sizes = TRUE]
  dispersion <- batch_dispersion(selected$batches, selected$reference)
  phi <- dispersion$dispersion[match(batch, dispersion$batch)]
  fit <- timer$run("final_ql_fit", fit_ql_model(supported, design,
    matrix(phi, nrow(supported), ncol(supported), byrow = TRUE), nthreads),
    "Fitting the model", function(x) cli::format_inline(
      "Fitted the model to {.val {nrow(x$fitted.values)}} gene{?s}"))
  moderated <- timer$run("contrast_moderation",
    shrink_batch_effects(fit, phi, batch, selected$reference,
      prepared$design$compared),
    "Estimating the batch effects", function(x) "Estimated the batch effects")

  structure(list(reference = selected$reference,
    reference_selection = selection,
    batches = selected$batches, contrasts = moderated$contrasts,
    uncertainty = moderated$uncertainty, dispersion = dispersion,
    fit = fit, prepared = prepared,
    timings = rbind(prepared$timings, timer$table())), class = "combat_model")
}

#' @rdname stages
#' @export
combat_adjust <- function(model, verbose = TRUE) {
  if (!inherits(model, "combat_model"))
    input_error("{.arg model} must come from {.fn combat_fit}.")
  check_verbose(verbose)
  prepared <- model$prepared
  contrasts <- model$contrasts
  sources <- setdiff(levels(prepared$batch), model$reference)
  genes <- rownames(model$fit$fitted.values)
  if (!is.numeric(contrasts$posterior_delta) ||
      !identical(contrasts$gene, rep(genes, length(sources))) ||
      !identical(contrasts$source_batch, rep(sources, each = length(genes))))
    input_error("{.code model$contrasts} must keep its rows in their original order, with a numeric {.field posterior_delta}.")
  timer <- new_timer(verbose)
  transported <- timer$run("mapping", map_counts(prepared$counts,
    prepared$keep, prepared$batch, model$reference, model$fit, contrasts,
    model$dispersion$dispersion[match(prepared$batch, model$dispersion$batch)],
    model$uncertainty), "Adjusting the counts", function(x) cli::format_inline(
      "Adjusted {.val {sum(x$mapping_valid)}} gene{?s} in ",
      "{.val {length(sources)}} batch{?es}"))
  tables <- timer$run("diagnostics", {
    tables <- make_result_tables(prepared, model, transported)
    c(tables, list(pca = sample_pca(prepared$dge, transported$counts, prepared$batch,
      prepared$group, tables$gene_status$status == "adjusted")))
  }, "Checking the result", function(x) "Checked the result")
  timings <- rbind(model$timings, timer$table())
  timings <- rbind(timings,
    data.frame(stage = "total", seconds = sum(timings$seconds)))
  warnings <- mapping_warnings(transported, prepared$design$compared)
  raise_warnings(warnings)
  build_combatrefql_result(prepared, model, transported, tables, timings,
    rbind(prepared$design$warnings, warnings), match.call())
}

#' @export
print.combat_prepared <- function(x, ...) {
  title_rule("ComBat-refQL prepared data",
    data_size(nrow(x$counts), ncol(x$counts), nlevels(x$batch)))
  cli::cli_text("{.val {sum(x$keep)}} gene{?s} can be adjusted")
  cli::cli_alert_info("Next: {.code combat_fit()}")
  invisible(x)
}

#' @export
print.combat_model <- function(x, ...) {
  title_rule("ComBat-refQL model", data_size(nrow(x$prepared$counts),
    ncol(x$prepared$counts), nlevels(x$prepared$batch)))
  reference <- short_name(x$reference)
  choice <- reference_choice(x$reference_selection)
  cli::cli_text("Reference: batch {.strong {reference}} ({choice})")
  cli::cli_verbatim("")
  cli::cli_verbatim(batch_bars(x$batches, x$dispersion))
  cli::cli_verbatim("")
  cli::cli_alert_info(
    "See {.code $batches} and {.code $contrasts}. Next: {.code combat_adjust()}",
    wrap = TRUE)
  invisible(x)
}

# The size of the data for the title, before it has been checked.
input_size <- function(counts, batch) {
  if (length(dim(counts)) != 2L || !is.atomic(batch) || is.null(batch) ||
      !is.null(dim(batch))) return("")
  data_size(nrow(counts), ncol(counts), length(unique(batch)))
}

check_nthreads <- function(x) if (!positive_integer(x))
  input_error("{.arg nthreads} must be one positive integer.")

check_verbose <- function(x) if (!isTRUE(x) && !isFALSE(x))
  input_error("{.arg verbose} must be {.val TRUE} or {.val FALSE}.")
