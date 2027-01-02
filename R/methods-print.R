#' @export
S7::method(print, CombatRefQLFit) <- function(x, ...) {
  shown <- summary(x)
  title_rule("ComBat-refQL fit", summary_size(shown))
  print_result(shown)
  print_next(shown)
  invisible(x)
}

#' @export
S7::method(print, CombatRefQLSummary) <- function(x, ...) {
  title_rule("ComBat-refQL summary", summary_size(x))
  print_result(x)
  print_statistics(x)
  invisible(x)
}

# S7 leaves a stand-in for the generic behind, and R would register the methods of
# combat_prepare() and combat_fit() with that instead of with print().
rm(print)

# A rule with a name and, when they fit, facts at the right. Otherwise the facts
# follow on their own line.
title_rule <- function(name, facts = "") {
  fits <- cli::ansi_nchar(name, "width") + cli::ansi_nchar(facts, "width") + 10L <=
    cli::console_width()
  cli::cli_verbatim(cli::rule(left = cli::style_bold(name),
    right = if (fits) facts else "", col = "cyan"))
  if (!fits) cli::cli_verbatim(facts)
}

data_size <- function(genes, samples, batches, groups = 0L) paste0(
  cli::pluralize("{genes} gene{?s}, {samples} sample{?s}, {batches} batch{?es}"),
  if (groups) cli::pluralize(", {groups} group{?s}"))

summary_size <- function(x) data_size(x@overview$genes, x@overview$samples,
  x@overview$batches, x@overview$groups)

# Batch names come from the user and may be long. They often differ at the end, so the
# middle is cut.
short_name <- function(x) vapply(as.character(x), function(name) {
  if (cli::ansi_nchar(name, "width") <= 20L) return(name)
  dots <- cli::symbol$ellipsis
  keep <- 20L - cli::ansi_nchar(dots, "width")
  chars <- strsplit(name, "")[[1L]]
  width <- cli::ansi_nchar(chars, "width")
  paste(c(chars[cumsum(width) <= keep %/% 2L], dots,
    chars[rev(cumsum(rev(width))) <= keep - keep %/% 2L]), collapse = "")
}, character(1L), USE.NAMES = FALSE)

# A line of `cells` for `share` (0 to 1), never empty, so that a small share shows.
bar <- function(share, cells) strrep(if (cli::is_utf8_output()) "\u2501" else "=",
  pmax(1L, round(share * cells)))

orange <- function(x) cli::make_ansi_style("orange")(x)

# How much of the differences between samples batch and group explain. `some`
# tells that genes were left out.
share_bars <- function(overview, some = FALSE) {
  before <- c(Batch = overview$batch_share_before, Group = overview$group_share_before)
  after <- c(overview$batch_share_after, overview$group_share_after)
  shown <- is.finite(before) & is.finite(after)
  if (!shown[["Batch"]]) return(invisible())
  cells <- min(24L, (cli::console_width() - 20L) %/% 2L)
  column <- function(share, colour)
    paste(colour(bar(share, cells)), percent_label(share))
  rows <- vapply(which(shown), function(i) {
    colour <- list(orange, cli::col_blue)[[i]]
    paste0(cli::ansi_align(names(before)[i], width = 8L),
      cli::ansi_align(column(before[[i]], colour), width = cells + 7L),
      column(after[[i]], colour))
  }, character(1L))
  cli::cli_text("Differences between samples explained by batch",
    if (shown[["Group"]]) " alone and by group alone",
    ", in % of all differences before adjustment", if (some) " (adjusted genes only)")
  cli::cli_verbatim(c(paste0(strrep(" ", 8L),
    cli::ansi_align(cli::style_bold("Before"), width = cells + 7L),
    cli::style_bold("After")), rows))
  cli::cli_verbatim("")
}

# What was achieved, and what to look at. `x` is a summary.
print_result <- function(x) {
  genes <- stats::setNames(x@gene_outcomes$genes, x@gene_outcomes$outcome)
  total <- sum(genes)
  adjusted <- genes[["adjusted"]]
  unsupported <- genes[["unsupported"]]
  failed <- genes[["failed"]]
  reference <- short_name(x@specification$reference_batch)
  if (adjusted) share_bars(x@overview, some = adjusted < total)
  if (adjusted) cli::cli_alert_success(
    paste("Adjusted {.val {adjusted}} of {.val {total}} gene{?s} to batch",
      "{.strong {reference}}, whose counts are unchanged"), wrap = TRUE)
  if (unsupported) cli::cli_alert_info(paste(
    "{.val {unsupported}} gene{?s} {?has/have} no counts in some batch and kept",
    "{?its/their} original counts. {?It still differs/They still differ} between",
    "batches: leave {?it/them} out of clustering and PCA"), wrap = TRUE)
  if (failed) cli::cli_alert_warning(
    paste("{.val {failed}} gene{?s} could not be adjusted and kept {?its/their}",
      "original counts"), wrap = TRUE)
  low <- x@confidence$genes[["low"]]
  if (low) cli::cli_alert_info(
    paste("{low} correction{?s} {?has/have} low confidence, see",
      "{.code ggplot2::autoplot(fit, type = \"corrections\")}"), wrap = TRUE)
  for (message in x@input_actions$message[x@input_actions$lossy])
    cli::cli_alert_info("{message}", wrap = TRUE)
  for (message in x@warnings$message) cli::cli_alert_warning("{message}", wrap = TRUE)
}

# What to do with the result. Genes that were not adjusted would bring the batches
# back into a clustering, so the code to leave them out is given.
print_next <- function(x) {
  genes <- stats::setNames(x@gene_outcomes$genes, x@gene_outcomes$outcome)
  counts <- if (genes[["adjusted"]] == sum(genes))
    "use the adjusted counts, {.code fit@counts}" else paste(
    "use the adjusted counts of the adjusted genes,",
    "{.code fit@counts[fit@gene_status$status == \"adjusted\", ]}")
  cli::cli_verbatim("")
  title_rule("Next")
  cli::cli_bullets(c(
    if (genes[["adjusted"]]) c("*" = paste(
      "Clustering, heatmaps, PCA or machine learning:", counts)),
    "*" = "Differential expression: use the original counts, with batch in the model",
    if (genes[["adjusted"]]) c("*" = "Plots: {.code ggplot2::autoplot(fit)}"),
    "*" = "Details: {.code summary(fit)}"))
}

print_statistics <- function(x) {
  cli::cli_verbatim("")
  title_rule("Batches")
  cli::cli_verbatim(batch_bars(x@batches, x@dispersion))
  counts <- x@confidence$genes[c("high", "moderate", "low")]
  if (sum(counts)) {
    cli::cli_verbatim("")
    title_rule("Corrections")
    paint <- list(cli::col_green, cli::col_yellow, cli::col_red)
    parts <- vapply(1:3, function(i) {
      text <- paste(counts[[i]], names(counts)[i])
      if (counts[[i]]) paint[[i]](text) else cli::col_silver(text)
    }, character(1L))
    cli::cli_text("{paste(parts, collapse = ', ')} confidence")
    cli::cli_text("Median shrinkage of each batch")
    cli::cli_verbatim(batch_values(x@shrinkage$source_batch,
      sprintf("%.1f%%", 100 * x@shrinkage$median_weight)))
  }
  cli::cli_verbatim("")
  title_rule("Model")
  reference <- short_name(x@specification$reference_batch)
  choice <- reference_choice(x@specification$reference_selection)
  cli::cli_text("Reference: batch {.strong {reference}} ({choice})")
  cli::cli_text("Dispersion of each batch")
  cli::cli_verbatim(batch_values(x@dispersion$batch, signif(x@dispersion$dispersion, 3)))
  cli::cli_dl(c(
    "Overlap of batch and biology" =
      "{round(x@overview$maximum_entanglement, 2)} (0 is none, 1 is complete)",
    "Residual degrees of freedom" = "{x@design$residual_df}",
    "Runtime" = "{round(x@timings$seconds[x@timings$stage == 'total'], 1)} s"))
}

# One aligned line per batch.
batch_values <- function(batches, values) {
  name <- short_name(batches)
  paste0("  ", cli::ansi_align(name,
    width = max(cli::ansi_nchar(name, "width")) + 3L), values)
}

# One line per batch: its variability relative to the reference.
batch_bars <- function(batches, dispersion) {
  name <- short_name(batches$batch)
  name_width <- max(cli::ansi_nchar(c("Batch", name), "width")) + 3L
  multiplier <- paste0(ifelse(dispersion$multiplier < 0.005, "<0.01",
    sprintf("%.2f", dispersion$multiplier)),
    if (cli::is_utf8_output()) "\u00d7" else "x")
  note <- ifelse(batches$selected, "reference",
    ifelse(batches$second_best, "runner-up", ""))
  note <- ifelse(dispersion$status == "borrowed",
    paste0(note, ifelse(nzchar(note), ", ", ""), "dispersion borrowed"), note)
  width <- cli::console_width()
  # Name, samples, line, multiplier and note. A note that does not fit gets its own line.
  cells <- max(8L, min(26L,
    width - name_width - max(nchar(multiplier)) - max(nchar(note)) - 13L))
  rows <- lapply(seq_along(name), function(i) {
    paint <- if (batches$selected[i]) cli::col_blue else orange
    row <- paste0(paint(cli::ansi_align(name[i], width = name_width)),
      cli::ansi_align(as.character(batches$samples[i]), width = 10L),
      paint(bar(dispersion$multiplier[i] / max(dispersion$multiplier), cells)), " ",
      multiplier[i])
    if (!nzchar(note[i])) return(row)
    if (cli::ansi_nchar(row, "width") + nchar(note[i]) + 2L <= width)
      return(paste0(row, "  ", cli::col_silver(note[i])))
    c(row, paste0(strrep(" ", name_width), cli::col_silver(note[i])))
  })
  title <- "Variability, compared with the reference"
  if (name_width + 10L + nchar(title) > width) title <- "Variability vs reference"
  c(cli::style_bold(paste0(cli::ansi_align("Batch", width = name_width),
    cli::ansi_align("Samples", width = 10L), title)), unlist(rows))
}
