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
                           fractional_counts = c("round", "error")) {
  fractional_counts <- match.arg(fractional_counts)
  timer <- new_timer()
  prepared <- timer$run("preparation",
    prepare_inputs(counts, batch, group, covariates, fractional_counts))
  prepared$dge <- timer$run("normalization", normalize_counts(prepared, "TMMwsp"))
  prepared$design <- build_design(prepared$batch, prepared$group,
    prepared$covariates)
  for (message in prepared$design$warnings$message) warn_combatrefql(
    "combatrefql_design_warning", literal(message), stage = "design",
    maximum_entanglement = prepared$design$maximum_entanglement)
  prepared$keep <- assess_support(prepared$counts, prepared$batch)
  prepared$timings <- timer$table()
  structure(prepared, class = "combat_prepared")
}

#' @rdname stages
#' @export
combat_fit <- function(prepared, reference = NULL, nthreads = 1L) {
  if (!inherits(prepared, "combat_prepared"))
    input_error("{.arg prepared} must come from {.fn combat_prepare}.")
  check_nthreads(nthreads)
  reference <- check_reference(reference, prepared$batch)
  batch <- prepared$batch
  design <- prepared$design$matrix
  timer <- new_timer()
  selected <- timer$run("reference", select_reference(prepared$dge, batch,
    prepared$group, prepared$covariates, reference, nthreads))

  supported <- prepared$dge[prepared$keep, , keep.lib.sizes = TRUE]
  preliminary <- timer$run("preliminary_ql_fit",
    fit_ql_model(supported, design, nthreads = nthreads, moderate = FALSE))
  dispersion <- timer$run("dispersion", {
    preliminary_phi <- matrix(as.numeric(preliminary$dispersion),
      nrow(supported), ncol(supported))
    information <- effective_residual_information(design, batch,
      preliminary$fitted.values, preliminary_phi, preliminary$weights)
    estimate_batch_dispersion(supported, batch, selected$reference,
      estimate_gene_dispersion(supported, design),
      preliminary$fitted.values, information)
  })
  fit <- timer$run("final_ql_fit",
    fit_ql_model(supported, design, dispersion$dispersion, nthreads))
  moderated <- timer$run("contrast_moderation",
    shrink_batch_effects(fit, dispersion$dispersion, batch, selected$reference,
      prepared$design$compared))

  structure(list(reference = selected$reference,
    reference_selection = if (is.null(reference)) "automatic" else "explicit",
    batches = selected$batches, contrasts = moderated$contrasts,
    uncertainty = moderated$uncertainty, dispersion = dispersion,
    fit = fit, prepared = prepared,
    timings = rbind(prepared$timings, timer$table())), class = "combat_model")
}

#' @rdname stages
#' @export
combat_adjust <- function(model) {
  if (!inherits(model, "combat_model"))
    input_error("{.arg model} must come from {.fn combat_fit}.")
  prepared <- model$prepared
  contrasts <- model$contrasts
  sources <- setdiff(levels(prepared$batch), model$reference)
  genes <- rownames(model$fit$fitted.values)
  if (!is.numeric(contrasts$posterior_delta) ||
      !identical(contrasts$gene, rep(genes, length(sources))) ||
      !identical(contrasts$source_batch, rep(sources, each = length(genes))))
    input_error("{.code model$contrasts} must keep its rows in their original order, with a numeric {.field posterior_delta}.")
  timer <- new_timer()
  transported <- timer$run("mapping", map_counts(prepared$counts,
    prepared$keep, prepared$batch, model$reference, model$fit, contrasts,
    model$dispersion, model$uncertainty))
  tables <- timer$run("diagnostics", c(
    make_result_tables(prepared, model, contrasts, model$dispersion,
      transported, prepared$keep),
    list(pca = sample_pca(prepared$counts, transported$counts, prepared$batch,
      prepared$group))))
  timings <- rbind(model$timings, timer$table())
  timings <- rbind(timings,
    data.frame(stage = "total", seconds = sum(timings$seconds)))
  if (nrow(transported$failures)) warn_combatrefql(
    "combatrefql_mapping_warning", mapping_failure_message(tables$gene_status),
    stage = "mapping")
  if (length(prepared$design$compared) && isTRUE(transported$overconfident > 0.1))
    warn_combatrefql("combatrefql_mapping_warning", sprintf(
      "For %.0f%% of genes, batches have too few samples per group to carry the uncertainty of the correction. Do not test the adjusted counts; use the original counts with batch in the model.",
      100 * transported$overconfident), stage = "mapping")
  build_combatrefql_result(prepared, model, transported, tables, timings,
    match.call())
}

#' @export
print.combat_prepared <- function(x, ...) {
  cli::cli_text("Prepared {nrow(x$counts)} genes \u00d7 {ncol(x$counts)} samples in {nlevels(x$batch)} batches; {sum(x$keep)} genes can be adjusted.")
  cli::cli_text("Next: {.fn combat_fit}")
  invisible(x)
}

#' @export
print.combat_model <- function(x, ...) {
  cli::cli_text("Batch effects of {nrow(x$fit$fitted.values)} genes against reference {x$reference} ({x$reference_selection}).")
  cli::cli_text("See {.code $batches} and {.code $contrasts}. Next: {.fn combat_adjust}")
  invisible(x)
}

check_nthreads <- function(x) if (!positive_integer(x))
  input_error("{.arg nthreads} must be one positive integer.")
