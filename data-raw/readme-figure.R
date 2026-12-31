# Draw man/figures/README-before-after.png: PCA of the bundled GFRN subset
# before and after adjustment. Run from the package root; needs devtools, which
# loads the package from the source tree.

devtools::load_all(".", quiet = TRUE)

gfrn <- readRDS("inst/extdata/gfrn-vignette.rds")
groups <- c(gfp = "GFP control", her2 = "HER2", egfr = "EGFR", kraswt = "KRAS")
fit <- combat_ref_ql(gfrn$counts, batch = gfrn$batch,
  group = unname(groups[as.character(gfrn$group)]), verbose = FALSE)

figure <- ggplot2::autoplot(fit, type = "samples") +
  ggplot2::labs(title = NULL, caption = NULL) +
  ggplot2::theme(legend.position = "bottom")

dir.create("man/figures", recursive = TRUE, showWarnings = FALSE)
ggplot2::ggsave("man/figures/README-before-after.png", figure,
  width = 8, height = 4.6, dpi = 200, bg = "white")
