#' Diagnostic plots for a ComBat-refQL fit
#'
#' @param object A [CombatRefQLFit] object returned by [combat_ref_ql()].
#' @param type Diagnostic plot to return. `"overview"` combines all four
#'   diagnostics; the other values return one `ggplot2` plot.
#' @param ... Reserved for the generic; currently ignored.
#' @return A `patchwork` overview or a regular `ggplot2` plot for an
#'   individual diagnostic.
#' @details
#' * `"overview"` combines all four diagnostics in a 2 × 2 layout.
#' * `"reference"` shows reference-selection scores and the selected batch.
#' * `"confidence"` shows per-correction confidence-score distributions.
#' * `"shrinkage"` compares raw and moderated batch effects.
#' * `"outcomes"` shows adjusted, unsupported, and failed gene proportions.
#' @name autoplot
#' @usage NULL
#' @examples
#' \dontrun{
#' set.seed(1)
#' counts <- matrix(stats::rpois(60, 20), nrow = 10,
#'   dimnames = list(paste0("gene", 1:10), paste0("sample", 1:6)))
#' fit <- combat_ref_ql(counts, batch = rep(c("A", "B"), each = 3),
#'   verbose = FALSE)
#' ggplot2::autoplot(fit)
#' ggplot2::autoplot(fit, type = "confidence")
#' }
#' @importFrom ggplot2 autoplot
#' @importFrom patchwork wrap_plots
#' @export
S7::method(autoplot, CombatRefQLFit) <- function(object,
                                                   type = c(
                                                     "overview",
                                                     "reference",
                                                     "confidence",
                                                     "shrinkage",
                                                     "outcomes"
  ), ...) {
  type <- match.arg(type)
  if (type == "overview") {
    return(wrap_plots(
      plot_reference(object),
      plot_confidence(object),
      plot_shrinkage(object),
      plot_outcomes(object),
      ncol = 2L
    ))
  }
  switch(type,
    reference = plot_reference(object),
    confidence = plot_confidence(object),
    shrinkage = plot_shrinkage(object),
    outcomes = plot_outcomes(object)
  )
}

utils::globalVariables(c(
  "batch", "outcome", "posterior_delta", "proportion", "raw_delta",
  "reference_score", "selected", "source_batch"
))

combatrefql_plot_theme <- function() {
  ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )
}

plot_reference <- function(object) {
  reference <- object@diagnostics$batches
  reference$batch <- factor(as.character(reference$batch),
    levels = rev(as.character(reference$batch)))
  reference$score_available <- is.finite(reference$reference_score)
  scored <- reference[reference$score_available, , drop = FALSE]
  unscored <- reference[!reference$score_available, , drop = FALSE]
  baseline <- if (nrow(scored) && all(scored$reference_score >= 0)) 0 else
    if (nrow(scored)) min(scored$reference_score) else 0

  p <- ggplot2::ggplot(reference, ggplot2::aes(y = batch))
  if (nrow(scored)) {
    p <- p +
      ggplot2::geom_segment(
        data = scored,
        ggplot2::aes(x = baseline, xend = reference_score, yend = batch),
        linewidth = 0.4
      ) +
      ggplot2::geom_point(
        data = scored,
        ggplot2::aes(x = reference_score, shape = selected),
        size = 3
      )
  }
  if (nrow(unscored)) {
    p <- p +
      ggplot2::geom_point(
        data = unscored,
        ggplot2::aes(x = baseline, shape = selected),
        size = 3
      ) +
      ggplot2::geom_text(
        data = unscored,
        ggplot2::aes(x = baseline, label = "not scored"),
        hjust = -0.1,
        na.rm = TRUE
      )
  }
  p +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(
      x = "Reference score",
      y = NULL,
      title = "Reference selection",
      shape = "Selected"
    ) +
    ggplot2::scale_shape_discrete(labels = c("FALSE" = "No", "TRUE" = "Yes")) +
    combatrefql_plot_theme()
}

plot_confidence <- function(object) {
  confidence <- object@diagnostics$correction_confidence
  if (any(!is.finite(confidence$confidence_score)) ||
      any(confidence$confidence_score < 0 | confidence$confidence_score > 1)) {
    stop("correction confidence scores must be finite values in [0, 1]",
      call. = FALSE)
  }
  confidence$source_batch <- factor(as.character(confidence$source_batch),
    levels = unique(as.character(confidence$source_batch)))
  ggplot2::ggplot(confidence, ggplot2::aes(x = source_batch,
      y = confidence_score)) +
    ggplot2::geom_boxplot(width = 0.55, outlier.shape = NA) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      x = NULL,
      y = "Confidence score",
      title = "Correction confidence"
    ) +
    combatrefql_plot_theme()
}

plot_shrinkage <- function(object) {
  contrasts <- object@diagnostics$batch_contrasts
  finite <- is.finite(contrasts$raw_delta) & is.finite(contrasts$posterior_delta)
  if (any(!finite)) {
    warning("non-finite batch contrasts were excluded from the shrinkage plot",
      call. = FALSE)
  }
  plot_data <- contrasts[finite, , drop = FALSE]
  plot_data$source_batch <- factor(as.character(plot_data$source_batch),
    levels = unique(as.character(plot_data$source_batch)))
  ggplot2::ggplot(plot_data, ggplot2::aes(x = raw_delta, y = posterior_delta)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.5) +
    ggplot2::geom_point(alpha = 0.2, size = 0.7) +
    ggplot2::facet_wrap(~ source_batch) +
    ggplot2::labs(
      x = "Raw batch effect",
      y = "Moderated batch effect",
      title = "Empirical-Bayes moderation"
    ) +
    combatrefql_plot_theme()
}

plot_outcomes <- function(object) {
  outcomes <- object@diagnostics$outcomes
  outcomes$outcome <- factor(outcomes$outcome,
    levels = c("adjusted", "unsupported", "failed"))
  ggplot2::ggplot(outcomes, ggplot2::aes(x = outcome, y = proportion)) +
    ggplot2::geom_col(width = 0.65) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      labels = function(x) paste0(round(100 * x), "%")
    ) +
    ggplot2::labs(
      x = NULL,
      y = "Genes (%)",
      title = "Gene outcomes"
    ) +
    combatrefql_plot_theme()
}
