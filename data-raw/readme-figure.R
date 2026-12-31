# Draw man/figures/README-before-after.png: PCA of the bundled GFRN subset
# before and after adjustment. Run from the package root; needs devtools, which
# loads the package from the source tree.

devtools::load_all(".", quiet = TRUE)

gfrn <- readRDS("inst/extdata/gfrn-vignette.rds")
fit <- combat_ref_ql(gfrn$counts, batch = gfrn$batch, group = gfrn$group,
  verbose = FALSE)

pca_panel <- function(counts, title) {
  pca <- stats::prcomp(t(edgeR::cpm(counts, log = TRUE, prior.count = 2)))
  explained <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  data <- data.frame(pca$x[, 1:2], batch = gfrn$batch, group = gfrn$group)
  ggplot2::ggplot(data, ggplot2::aes(PC1, PC2, colour = batch,
      shape = group)) +
    ggplot2::geom_point(size = 2.8, alpha = 0.85) +
    # Okabe-Ito colours stay distinct with colour-vision deficiency.
    ggplot2::scale_colour_manual(values = c("#0072B2", "#D55E00", "#009E73"),
      name = "Batch") +
    ggplot2::scale_shape_manual(values = c(16, 17, 15, 18), name = "Group",
      labels = c(gfp = "GFP control", her2 = "HER2", egfr = "EGFR",
        kraswt = "KRAS")) +
    ggplot2::labs(title = title,
      x = sprintf("PC1 (%.1f%% of variance)", explained[1L]),
      y = sprintf("PC2 (%.1f%% of variance)", explained[2L])) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(colour = "grey75", fill = NA),
      plot.title = ggplot2::element_text(face = "bold"))
}

figure <- patchwork::wrap_plots(
  pca_panel(gfrn$counts, "Before: one cluster per batch"),
  pca_panel(fit@counts, "After: controls overlap"),
  guides = "collect"
) & ggplot2::theme(legend.position = "bottom")

dir.create("man/figures", recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave("man/figures/README-before-after.png", figure,
  width = 9, height = 5, dpi = 200, bg = "white")
