# Draw man/figures/graphical-abstract.png from the bundled GFRN subset: left, each
# sample from its raw to its adjusted counts on one shared PCA; right, a PCA of
# the adjusted counts. Run from the package root; needs devtools and ragg.

devtools::load_all(".", quiet = TRUE)
library(ggplot2)

gfrn <- readRDS("inst/extdata/gfrn-vignette.rds")
fit <- combat_ref_ql(gfrn$counts, gfrn$batch, gfrn$group, verbose = FALSE)
log_cpm <- function(x) edgeR::cpm(x, log = TRUE, prior.count = 1)
n <- ncol(gfrn$counts)
shared <- prcomp(t(cbind(log_cpm(gfrn$counts), log_cpm(fit@counts))), rank. = 2)$x
samples <- data.frame(batch = as.character(gfrn$batch), group = gfrn$group,
  x = shared[1:n, 1], y = shared[1:n, 2],
  xend = shared[n + 1:n, 1], yend = shared[n + 1:n, 2])
adjusted <- subset(fit@diagnostics$pca, stage == "After")
adjusted$batch <- samples$batch
adjusted$group <- samples$group
reference <- fit@diagnostics$batches$batch[fit@diagnostics$batches$selected]
moved <- subset(samples, batch != reference)

look <- list(
  scale_fill_manual(values = batch_colours(fit@diagnostics$batches),
    aesthetics = c("colour", "fill"), guide = "none"),
  scale_shape_manual(values = c(gfp = 21, her2 = 24, egfr = 22, kraswt = 23),
    guide = "none"),
  coord_cartesian(clip = "off"), theme_void(base_family = "Source Sans 3"),
  theme(plot.title = element_text(size = 21, face = "bold", colour = plot_ink,
    margin = margin(b = 22)),
    plot.margin = margin(14, 14, 14, 14)))
points <- function(...) geom_point(aes(shape = group, fill = batch), ...,
  size = 4.2, colour = "white", stroke = 0.6)
name <- function(x, y, label, ...) annotate("text", x = x, y = y, label = label,
  family = "Source Sans 3", size = 6, colour = plot_ink, ...)

centre <- function(d, x = "x", y = "y") c(mean(d[[x]]), mean(d[[y]]))
one <- centre(subset(samples, batch == "1"))
two <- centre(subset(samples, batch == "2"))
ref <- centre(subset(samples, batch == reference))
journey <- ggplot(samples, aes(x, y)) +
  annotate("point", ref[1], ref[2], size = 25, colour = plot_blue, alpha = 0.13) +
  geom_curve(aes(xend = xend, yend = yend, colour = batch),
    subset(moved, batch == "1"), curvature = -0.2, linewidth = 0.6, alpha = 0.4) +
  geom_curve(aes(xend = xend, yend = yend, colour = batch),
    subset(moved, batch == "2"), curvature = 0.2, linewidth = 0.6, alpha = 0.4) +
  points() +
  name(one[1] + 3, one[2] - 1, "Batch 1", hjust = 0) +
  name(two[1], two[2] - 4, "Batch 2") +
  name(ref[1], ref[2] + 5, "Reference batch") +
  labs(title = "Adjustment") + look

at <- function(...) centre(subset(adjusted, group %in% c(...)), "PC1", "PC2")
after <- ggplot(adjusted, aes(PC1, PC2)) + points() +
  name(at("gfp")[1], at("gfp")[2] + 2.6, "Controls, EGFR", hjust = 0.3) +
  name(at("kraswt")[1], at("kraswt")[2] - 1.7, "KRAS") +
  name(at("her2")[1] + 0.6, at("her2")[2], "HER2", hjust = 0) +
  labs(title = "Adjusted counts") + look

ggsave("man/figures/graphical-abstract.png",
  patchwork::wrap_plots(journey, after, widths = c(1.6, 1)),
  device = ragg::agg_png, width = 9, height = 4, dpi = 180, bg = "white")
