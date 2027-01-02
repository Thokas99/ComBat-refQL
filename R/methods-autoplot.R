#' Diagnostic plots for a ComBat-refQL fit
#'
#' @param object A [CombatRefQLFit] object returned by [combat_ref_ql()].
#' @param type Plot to return. `"overview"` stacks the other three.
#' @param ... Reserved for the generic; currently ignored.
#' @return A `patchwork` overview or a regular `ggplot2` plot for an
#'   individual diagnostic.
#' @details
#' * `"samples"`: did the batches come together and the groups stay apart? A PCA
#'   of the adjusted genes before and after, with the share of the variation that only batch
#'   or only group explains, out of the variation before. Lines join the same group across batches.
#' * `"corrections"`: how large is each correction, and which should you
#'   distrust? The change applied to each gene against its mean count, marked by
#'   confidence.
#' * `"reference"`: was the reference a sensible choice? The variation within
#'   each batch, lowest first.
#'
#' The reference batch is always blue. With more than five groups, the shapes are
#' left out.
#' @name autoplot
#' @usage NULL
#' @examples
#' set.seed(1)
#' counts <- matrix(stats::rpois(60, 20), nrow = 10,
#'   dimnames = list(paste0("gene", 1:10), paste0("sample", 1:6)))
#' fit <- combat_ref_ql(counts, batch = rep(c("A", "B"), each = 3),
#'   verbose = FALSE)
#' ggplot2::autoplot(fit)
#' ggplot2::autoplot(fit, type = "samples")
#' @importFrom ggplot2 autoplot
#' @importFrom patchwork wrap_plots
#' @export
S7::method(autoplot, CombatRefQLFit) <- function(object,
    type = c("overview", "samples", "corrections", "reference"), ...) {
  switch(match.arg(type),
    samples = plot_samples(object),
    corrections = plot_corrections(object),
    reference = plot_reference(object),
    overview = {
      batches <- nrow(object@diagnostics$batches)
      wrap_plots(plot_samples(object), plot_corrections(object),
        plot_reference(object), ncol = 1L,
        heights = c(4, 3.5 * ceiling((batches - 1) / 4), max(1.3, 0.35 * batches)))
    })
}

utils::globalVariables(c("PC1", "PC2", "applied", "batch", "bcv", "confidence",
  "expression", "gene", "group", "label", "selected", "text", "xend", "yend"))

plot_ink <- "#1B2430"
plot_muted <- "#5B6673"
plot_blue <- "#0072B2"
plot_orange <- "#D55E00"

combatrefql_plot_theme <- function() {
  ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = plot_ink),
      plot.title = ggplot2::element_text(face = "bold", size = 13),
      plot.title.position = "plot",
      plot.subtitle = ggplot2::element_text(colour = plot_muted,
        margin = ggplot2::margin(b = 10)),
      plot.caption = ggplot2::element_text(hjust = 0, colour = plot_muted),
      plot.caption.position = "plot",
      axis.line = ggplot2::element_line(colour = "grey70", linewidth = 0.3),
      axis.ticks = ggplot2::element_line(colour = "grey70", linewidth = 0.3),
      axis.text = ggplot2::element_text(colour = plot_muted),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(colour = plot_ink, hjust = 0,
        lineheight = 1.1),
      strip.clip = "off",
      panel.spacing = ggplot2::unit(18, "pt"),
      legend.key.size = ggplot2::unit(14, "pt")
    )
}

# The reference is always blue, so it can be followed from plot to plot.
batch_colours <- function(batches) {
  others <- batches$batch[!batches$selected]
  hues <- c(plot_orange, "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000",
    "#8C6D31")
  if (length(others) > length(hues))
    hues <- grDevices::hcl.colors(length(others), "Dark 3")
  colours <- stats::setNames(rep(plot_blue, nrow(batches)), batches$batch)
  colours[others] <- hues[seq_along(others)]
  colours
}

# PCA of the most variable genes among the adjusted ones, before and after. Genes that
# kept their counts would hide what the adjustment did. The counts before
# adjustment are not kept in the fit, so this is computed while they are at hand.
sample_pca <- function(before, after, batch, group, adjusted) {
  log_cpm <- function(dge) edgeR::cpm(dge, log = TRUE, prior.count = 2)
  before <- log_cpm(before)
  spread <- rowSums((before - rowMeans(before))^2)
  # Without any adjusted gene the result is not shown, so all genes will do.
  if (any(adjusted)) spread[!adjusted] <- NA
  top <- utils::head(order(spread, decreasing = TRUE, na.last = NA), 1000L)
  # Both stages are shares of the variation before, so that they can be compared.
  total <- sum(spread[top])
  after <- edgeR::DGEList(after)
  # About 5000 genes are enough for the library sizes of a plot.
  some <- seq(1L, nrow(after), by = ceiling(nrow(after) / 5000))
  after$samples$norm.factors <- edgeR::normLibSizes(after$counts[some, , drop = FALSE],
    lib.size = after$samples$lib.size, method = "TMMwsp")
  biology <- if (is.null(group)) rep(1, length(batch)) else
    stats::model.matrix(~ group)
  batches <- stats::model.matrix(~ batch)
  one <- function(stage, values) {
    y <- scale(t(values), scale = FALSE)
    unexplained <- function(x) sum(stats::lm.fit(x, y)$residuals^2) / total
    both <- unexplained(cbind(biology, batches))
    # A single gene has no second component.
    pc <- cbind(stats::prcomp(y, center = FALSE, rank. = 2L)$x, 0)
    data.frame(sample = colnames(values), stage = stage, PC1 = pc[, 1L],
      PC2 = pc[, 2L], batch_share = unexplained(as.matrix(biology)) - both,
      group_share = if (is.null(group)) NA_real_ else
        unexplained(batches) - both,
      row.names = NULL, stringsAsFactors = FALSE)
  }
  rbind(one("Before", before[top, , drop = FALSE]),
    one("After", log_cpm(after[top, , keep.lib.sizes = TRUE])))
}

percent_label <- function(x)
  ifelse(x < 0.01, "<1%", paste0(round(100 * x), "%"))

plot_samples <- function(object) {
  pca <- object@diagnostics$pca
  samples <- object@samples[match(pca$sample, object@samples$sample), ]
  pca$batch <- factor(samples$batch, object@diagnostics$batches$batch)
  pca$group <- samples$group
  panel <- paste0(pca$stage, "\nbatch ", percent_label(pca$batch_share),
    ifelse(is.na(pca$group_share), "",
      paste0(", group ", percent_label(pca$group_share))))
  pca$panel <- factor(panel, unique(panel))
  groups <- length(unique(stats::na.omit(pca$group)))
  # Only five shapes can be filled, so with more groups the shape is left out.
  shapes <- groups > 0L && groups <= 5L
  # Batches are comparable only within a group: join the centre of each batch to
  # the centre of its group.
  within <- list(panel = pca$panel,
    group = if (groups) pca$group else rep("all", nrow(pca)))
  centres <- stats::aggregate(pca[c("PC1", "PC2")],
    c(within, list(batch = pca$batch)), mean)
  centres$xend <- stats::ave(centres$PC1, centres$panel, centres$group)
  centres$yend <- stats::ave(centres$PC2, centres$panel, centres$group)
  ggplot2::ggplot(pca, ggplot2::aes(PC1, PC2)) +
    ggplot2::geom_segment(ggplot2::aes(xend = xend, yend = yend), centres,
      colour = "#8FA3B5", linewidth = 0.5, lineend = "round") +
    (if (shapes)
      ggplot2::geom_point(ggplot2::aes(fill = batch, shape = group), size = 2.8,
        colour = "white", stroke = 0.4) else
      ggplot2::geom_point(ggplot2::aes(fill = batch), size = 2.8, shape = 21,
        colour = "white", stroke = 0.4)) +
    (if (shapes) ggplot2::scale_shape_manual("Group",
      values = c(21, 24, 22, 23, 25)[seq_len(groups)],
      guide = ggplot2::guide_legend(override.aes = list(fill = plot_muted)))) +
    ggplot2::facet_wrap(~ panel, scales = "free") +
    ggplot2::scale_fill_manual("Batch",
      values = batch_colours(object@diagnostics$batches),
      guide = ggplot2::guide_legend(override.aes = list(shape = 21))) +
    ggplot2::labs(title = "Did the batches come together?",
      subtitle = paste("Lines join", if (groups) "the same group across batches."
        else "the batch centres.", "After adjustment, colours should mix."),
      caption = "Percentages are of the variation before adjustment.") +
    combatrefql_plot_theme()
}

plot_corrections <- function(object) {
  contrasts <- object@diagnostics$batch_contrasts
  confidence <- object@diagnostics$correction_confidence
  corrections <- data.frame(gene = contrasts$gene,
    source_batch = contrasts$source_batch,
    expression = rowMeans(object@counts)[contrasts$gene],
    applied = -contrasts$posterior_delta / log(2),
    clear = abs(contrasts$raw_delta) > 2 * contrasts$ql_se,
    confidence = factor(confidence$confidence_label,
      c("high", "moderate", "low")))
  corrections <- corrections[confidence$mapping_valid, , drop = FALSE]
  if (!nrow(corrections))
    input_error("No gene was adjusted, so there are no corrections to plot.")
  sizes <- table(object@samples$batch)
  corrections$panel <- unsplit(lapply(
    split(corrections, corrections$source_batch), function(x) rep(sprintf(
      "Batch %s (n = %d)\n%.0f%% of genes beyond noise\nmedian change %.2f-fold",
      x$source_batch[1L], sizes[[x$source_batch[1L]]], 100 * mean(x$clear),
      2^stats::median(abs(x$applied))), nrow(x))), corrections$source_batch)
  corrections$panel <- factor(corrections$panel, unique(corrections$panel))
  # Doubtful genes are drawn last, on top.
  corrections <- corrections[order(corrections$confidence), , drop = FALSE]
  worst <- corrections[corrections$confidence == "low", , drop = FALSE]
  worst <- worst[order(-abs(worst$applied)), , drop = FALSE]
  worst <- worst[stats::ave(seq_len(nrow(worst)), worst$panel,
    FUN = seq_along) <= 5, , drop = FALSE]
  unchanged <- sum(object@gene_status$status != "adjusted")
  fold <- function(x) ifelse(x == 0, "1",
    paste0(ifelse(x < 0, "\u00f7", "\u00d7"), 2^abs(x)))
  ggplot2::ggplot(corrections, ggplot2::aes(expression, applied)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(colour = confidence, shape = confidence,
      size = confidence, alpha = confidence), show.legend = TRUE) +
    ggplot2::geom_text(ggplot2::aes(label = gene), data = worst, size = 2.8,
      hjust = "inward", vjust = -0.9, colour = plot_ink, check_overlap = TRUE) +
    ggplot2::facet_wrap(~ panel, ncol = min(4L, nlevels(corrections$panel)),
      axes = "all", axis.labels = "margins") +
    ggplot2::scale_x_log10(n.breaks = 4L, labels = function(x)
      format(x, big.mark = ",", scientific = FALSE, trim = TRUE,
        drop0trailing = TRUE),
      guide = ggplot2::guide_axis(check.overlap = TRUE)) +
    ggplot2::scale_y_continuous(labels = fold,
      breaks = function(x) unique(round(pretty(x))),
      expand = ggplot2::expansion(mult = 0.08)) +
    ggplot2::expand_limits(y = c(-1, 1)) +
    ggplot2::scale_colour_manual("Confidence", drop = FALSE,
      values = c(high = "#8FA3B5", moderate = "#E69F00", low = plot_orange)) +
    ggplot2::scale_shape_manual("Confidence", drop = FALSE,
      values = c(high = 16, moderate = 15, low = 17)) +
    ggplot2::scale_size_manual("Confidence", drop = FALSE,
      values = c(high = 0.9, moderate = 1.3, low = 1.9)) +
    ggplot2::scale_alpha_manual("Confidence", drop = FALSE,
      values = c(high = 0.45, moderate = 0.8, low = 0.9)) +
    ggplot2::guides(colour = ggplot2::guide_legend(
      override.aes = list(size = 2.5, alpha = 1))) +
    ggplot2::labs(title = "Which corrections should you distrust?",
      subtitle = "Each point is a gene. Check those with low confidence.",
      x = "Mean adjusted count", y = "Change applied to the counts",
      caption = paste0(
        "Without a batch effect, about 5% of genes are beyond noise.",
        if (unchanged) sprintf("\n%d genes kept their original counts.",
          unchanged))) +
    combatrefql_plot_theme()
}

plot_reference <- function(object) {
  reference <- object@diagnostics$batches
  reference$bcv <- sqrt(reference$reference_score)
  reference$bcv[!is.finite(reference$bcv)] <- NA
  reference <- reference[order(reference$bcv), , drop = FALSE]
  label <- sprintf("%s (n = %d)", reference$batch, reference$samples)
  reference$label <- factor(label, rev(label))
  reference$text <- paste0(ifelse(is.na(reference$bcv), "not scored",
    sprintf("%.1f%%", 100 * reference$bcv)),
    ifelse(reference$selected, "  reference", ""))
  ggplot2::ggplot(reference, ggplot2::aes(bcv, label, colour = selected)) +
    ggplot2::geom_segment(ggplot2::aes(xend = 0, yend = label), linewidth = 1,
      na.rm = TRUE, show.legend = FALSE) +
    ggplot2::geom_point(size = 3.5, na.rm = TRUE, show.legend = FALSE) +
    ggplot2::geom_text(ggplot2::aes(x = ifelse(is.na(bcv), 0, bcv),
      label = paste0("   ", text)), hjust = 0, size = 3.4, colour = plot_ink) +
    ggplot2::scale_colour_manual(
      values = c("FALSE" = "#A9B4BF", "TRUE" = plot_blue)) +
    ggplot2::scale_x_continuous(labels = function(x) paste0(100 * x, "%"),
      limits = c(0, 1.3 * max(reference$bcv, na.rm = TRUE)),
      expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(title = "Was the reference a sensible choice?", y = NULL,
      subtitle = "It should vary little and have several samples.",
      x = "Variation within the batch (common BCV)") +
    combatrefql_plot_theme() +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(colour = plot_ink, size = 11))
}
