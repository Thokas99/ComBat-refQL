#' @export
S7::method(print, CombatRefQLFit) <- function(x, ...) {
  cli::cli_h1("ComBat-refQL fit")
  print_overview(summary(x))
  cli::cli_alert_info("Next: {.code fit@counts}, {.code summary(fit)} or {.code ggplot2::autoplot(fit)}.")
  invisible(x)
}

#' @export
S7::method(print, CombatRefQLSummary) <- function(x, ...) {
  cli::cli_h1("ComBat-refQL summary")
  print_overview(x)
  cli::cli_h2("Batches")
  cli::cli_verbatim(utils::capture.output(print(batch_table(x), row.names = FALSE)))
  cli::cli_h2("Model")
  cli::cli_dl(c(
    "Overlap of batch and biology" =
      "{round(x@overview$maximum_entanglement, 2)} (0 is none, 1 is complete)",
    "Residual degrees of freedom" = "{x@design$residual_df}",
    "Runtime" = "{round(x@timings$seconds[x@timings$stage == 'total'], 1)} s"))
  invisible(x)
}

# S7 leaves a stand-in for the generic behind, and R would register the methods of
# combat_prepare() and combat_fit() with that instead of with print().
rm(print)

# What both print methods start with. `x` is a summary.
print_overview <- function(x) {
  genes <- stats::setNames(x@gene_outcomes$genes, x@gene_outcomes$outcome)
  share <- sprintf("%.1f%%", 100 * genes / sum(genes))
  names(share) <- names(genes)
  confidence <- x@confidence$genes
  reference <- x@specification$reference_batch
  choice <- reference_choice(x@specification$reference_selection)
  groups <- x@overview$groups
  cli::cli_text("{x@overview$genes} gene{?s} \u00d7 {x@overview$samples} sample{?s} in {x@overview$batches} batches{if (groups) cli::pluralize(', {groups} group{?s}')}")
  cli::cli_dl(c(
    "Reference" = "{reference} ({choice})",
    "Adjusted" = "{genes[['adjusted']]} gene{?s} ({share[['adjusted']]})",
    if (genes[["unsupported"]]) c("Unchanged" =
      "{genes[['unsupported']]} gene{?s} ({share[['unsupported']]}) without counts in some batch"),
    if (genes[["failed"]]) c("Failed" =
      "{genes[['failed']]} gene{?s} ({share[['failed']]}), original counts kept"),
    "Corrections" = "{confidence[['high']]} of high confidence, {confidence[['moderate']]} moderate, {confidence[['low']]} low"))
  low <- confidence[["low"]]
  if (low) cli::cli_alert_info(
    "{low} correction{?s} {?has/have} low confidence, see {.code ggplot2::autoplot(fit, type = \"corrections\")}")
  for (message in x@input_actions$message[x@input_actions$lossy])
    cli::cli_alert_info("{message}")
  for (message in x@warnings$message) cli::cli_alert_warning("{message}")
}

batch_table <- function(x) {
  batches <- x@batches
  dispersion <- x@dispersion
  shrunk <- x@shrinkage$median_weight[match(batches$batch, x@shrinkage$source_batch)]
  note <- ifelse(batches$selected, "reference",
    ifelse(batches$second_best, "runner-up", ""))
  note <- ifelse(dispersion$status == "borrowed",
    paste0(note, ifelse(nzchar(note), ", ", ""), "dispersion borrowed"), note)
  data.frame(batch = batches$batch, samples = batches$samples,
    dispersion = signif(dispersion$dispersion, 3),
    "vs reference" = sprintf("%.3g\u00d7", dispersion$multiplier),
    shrinkage = ifelse(is.na(shrunk), "", sprintf("%.1f%%", 100 * shrunk)),
    note = note, check.names = FALSE)
}
