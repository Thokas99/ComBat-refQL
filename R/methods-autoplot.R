#' Diagnostic plots for a ComBat-refQL fit
#'
#' @param object A [CombatRefQLFit] object returned by [combat_ref_ql()].
#' @param type Plot to return. `"overview"` stacks the other three.
#' @param ... Reserved for the generic; currently ignored.
#' @return A `patchwork` overview or a regular `ggplot2` plot for an
#'   individual diagnostic.
#' @details
#' * `"samples"`: did the batches come together and the groups stay apart? A PCA
#'   before and after adjustment, with the share of the variation that only batch
#'   or only group explains.
#' * `"corrections"`: how large is each correction, and which should you
#'   distrust? The applied change of each gene against its confidence score.
#' * `"reference"`: was the reference a sensible choice? The variation within
#'   each batch.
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

utils::globalVariables(c("PC1", "PC2", "applied", "batch", "bcv",
  "confidence_score", "gene", "group", "label", "low", "selected", "text"))

plot_blue <- "#0072B2"
plot_orange <- "#D55E00"

combatrefql_plot_theme <- function() {
  ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      plot.caption = ggplot2::element_text(hjust = 0, colour = "grey30"),
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(hjust = 0)
    )
}

# PCA of the most variable genes before and after adjustment. The counts before
# adjustment are not kept in the fit, so this is computed while they are at hand.
sample_pca <- function(before, after, batch, group) {
  log_cpm <- function(x) edgeR::cpm(edgeR::normLibSizes(edgeR::DGEList(x)),
    log = TRUE, prior.count = 2)
  before <- log_cpm(before)
  spread <- rowSums((before - rowMeans(before))^2)
  top <- utils::head(order(spread, decreasing = TRUE), 1000L)
  biology <- if (is.null(group)) rep(1, length(batch)) else
    stats::model.matrix(~ group)
  batches <- stats::model.matrix(~ batch)
  one <- function(stage, values) {
    y <- scale(t(values[top, , drop = FALSE]), scale = FALSE)
    unexplained <- function(x) sum(stats::lm.fit(x, y)$residuals^2) / sum(y^2)
    both <- unexplained(cbind(biology, batches))
    pc <- stats::prcomp(y, center = FALSE, rank. = 2L)$x
    data.frame(sample = colnames(values), stage = stage, PC1 = pc[, 1L],
      PC2 = pc[, 2L], batch_share = unexplained(as.matrix(biology)) - both,
      group_share = if (is.null(group)) NA_real_ else
        unexplained(batches) - both,
      row.names = NULL, stringsAsFactors = FALSE)
  }
  rbind(one("Before", before), one("After", log_cpm(after)))
}

plot_samples <- function(object) {
  pca <- object@diagnostics$pca
  samples <- object@samples[match(pca$sample, object@samples$sample), ]
  pca$batch <- factor(samples$batch, object@diagnostics$batches$batch)
  pca$group <- samples$group
  percent <- function(x) ifelse(x < 0.01, "<1%", paste0(round(100 * x), "%"))
  panel <- paste0(pca$stage, ": batch explains ", percent(pca$batch_share),
    ifelse(is.na(pca$group_share), "",
      paste0(", group ", percent(pca$group_share))))
  pca$panel <- factor(panel, unique(panel))
  batches <- nlevels(pca$batch)
  groups <- length(unique(stats::na.omit(pca$group)))
  # More than six shapes cannot be told apart, so the group is then left out.
  shapes <- groups > 0L && groups <= 6L
  p <- ggplot2::ggplot(pca, ggplot2::aes(PC1, PC2, colour = batch)) +
    ggplot2::facet_wrap(~ panel, scales = "free") +
    ggplot2::scale_colour_manual(values = if (batches <= 8L)
      c(plot_blue, plot_orange, "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
        "#000000", "#F0E442")[seq_len(batches)] else
      grDevices::hcl.colors(batches, "Dark 3")) +
    ggplot2::labs(title = "Samples before and after adjustment",
      colour = "Batch", caption = if (groups)
        "Good: batches mix and groups stay apart." else "Good: batches mix.") +
    combatrefql_plot_theme()
  if (shapes) p + ggplot2::geom_point(ggplot2::aes(shape = group), size = 2.5,
    alpha = 0.8) + ggplot2::scale_shape_manual("Group",
      values = c(16, 17, 15, 18, 3, 4)[seq_len(groups)]) else p + ggplot2::geom_point(size = 2.5, alpha = 0.8)
}

plot_corrections <- function(object) {
  contrasts <- object@diagnostics$batch_contrasts
  confidence <- object@diagnostics$correction_confidence
  corrections <- data.frame(gene = contrasts$gene,
    source_batch = contrasts$source_batch,
    applied = -contrasts$posterior_delta / log(2),
    clear = abs(contrasts$raw_delta) > 2 * contrasts$ql_se,
    confidence_score = confidence$confidence_score,
    low = confidence$confidence_label == "low")
  corrections <- corrections[confidence$mapping_valid, , drop = FALSE]
  sizes <- table(object@samples$batch)
  corrections$panel <- unsplit(lapply(
    split(corrections, corrections$source_batch), function(x) rep(sprintf(
      "Batch %s (n = %d)\n%.0f%% of genes beyond noise\nmedian change %.2f-fold",
      x$source_batch[1L], sizes[[x$source_batch[1L]]], 100 * mean(x$clear),
      2^stats::median(abs(x$applied))), nrow(x))), corrections$source_batch)
  corrections$panel <- factor(corrections$panel, unique(corrections$panel))
  worst <- corrections[corrections$low, , drop = FALSE]
  worst <- worst[order(-abs(worst$applied)), , drop = FALSE]
  worst <- worst[stats::ave(seq_len(nrow(worst)), worst$panel,
    FUN = seq_along) <= 5, , drop = FALSE]
  unchanged <- sum(object@gene_status$status != "adjusted")
  limit <- 1.15 * max(abs(corrections$applied), 1)
  ggplot2::ggplot(corrections, ggplot2::aes(applied, confidence_score)) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0.5,
      fill = "grey92") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(colour = low), alpha = 0.35, size = 1,
      show.legend = FALSE) +
    ggplot2::geom_text(ggplot2::aes(label = gene), data = worst, size = 2.8,
      vjust = -0.6, check_overlap = TRUE) +
    ggplot2::facet_wrap(~ panel, ncol = min(4L, nlevels(corrections$panel))) +
    ggplot2::scale_colour_manual(
      values = c("FALSE" = plot_blue, "TRUE" = plot_orange)) +
    ggplot2::coord_cartesian(xlim = c(-limit, limit), ylim = c(0, 1)) +
    ggplot2::labs(title = "Size and confidence of the corrections",
      x = "Change applied to the counts (log2)", y = "Confidence score",
      caption = paste0("Distrust genes in the grey area. ",
        "Without a batch effect, about 5% of genes are beyond noise.",
        if (unchanged) sprintf("\n%d genes kept their original counts.",
          unchanged))) +
    combatrefql_plot_theme()
}

plot_reference <- function(object) {
  reference <- object@diagnostics$batches
  scored <- any(is.finite(reference$reference_score))
  # An explicit reference is not scored, so its fitted dispersions stand in.
  reference$bcv <- sqrt(if (scored) reference$reference_score else {
    dispersion <- object@diagnostics$dispersion
    as.vector(tapply(dispersion$source_dispersion, dispersion$batch,
      stats::median)[reference$batch])
  })
  reference$bcv[!is.finite(reference$bcv)] <- NA
  label <- sprintf("%s (n = %d)", reference$batch, reference$samples)
  reference$label <- factor(label, rev(label))
  reference$text <- paste0(ifelse(is.na(reference$bcv), "not scored",
    sprintf("%.1f%%", 100 * reference$bcv)),
    ifelse(reference$selected, "  reference", ""))
  ggplot2::ggplot(reference, ggplot2::aes(bcv, label)) +
    ggplot2::geom_point(ggplot2::aes(colour = selected), size = 3,
      na.rm = TRUE, show.legend = FALSE) +
    ggplot2::geom_text(ggplot2::aes(x = ifelse(is.na(bcv), 0, bcv),
      label = paste0("  ", text)), hjust = 0, size = 3.2) +
    ggplot2::scale_colour_manual(
      values = c("FALSE" = "grey40", "TRUE" = plot_blue)) +
    ggplot2::scale_x_continuous(labels = function(x) paste0(100 * x, "%"),
      limits = c(0, 1.4 * max(reference$bcv, na.rm = TRUE))) +
    ggplot2::labs(title = "Choice of reference", y = NULL,
      x = if (scored) "Variation within the batch (common BCV)" else
        "Variation within the batch (median BCV)",
      caption = "Good: the reference varies little and has several samples.") +
    combatrefql_plot_theme()
}
