# Draw man/figures/graphical-abstract.png: the two steps of the method on one gene
# of the bundled GFRN subset. Run from the package root, optionally with another
# output file; needs devtools and ragg.

devtools::load_all(".", quiet = TRUE)
library(ggplot2)

gene <- "TIMP1"
gfrn <- readRDS("inst/extdata/gfrn-vignette.rds")
model <- combat_fit(combat_prepare(gfrn$counts, gfrn$batch, gfrn$group))
offset <- as.matrix(edgeR::expandAsMatrix(model$fit$offset,
  dim(model$fit$fitted.values)))[match(gene, rownames(model$fit$fitted.values)), ]
level <- function(counts) log2(counts[gene, ]) - offset / log(2)
shifted <- model
shifted$uncertainty[] <- 0 # removes the batch effect and adds no noise

set.seed(2)
samples <- data.frame(batch = as.character(gfrn$batch), group = gfrn$group,
  raw = level(gfrn$counts), shifted = level(combat_adjust(shifted)@counts),
  final = level(combat_adjust(model)@counts))
# The reference first, and within each batch its groups side by side.
order <- c(model$reference, setdiff(unique(samples$batch), model$reference))
samples$x <- match(samples$batch, order) +
  ifelse(samples$group == "gfp", -0.22, 0.22) + stats::runif(nrow(samples), -0.15, 0.15)

steps <- c("Measured", "Shift each batch", "Keep the doubt")
# The last panel zooms in, because the added spread is small next to the shift.
step <- function(name, from, to, seen) {
  scaled <- function(y) (y - min(seen)) / diff(range(seen))
  transform(samples, step = factor(name, steps), from = scaled(samples[[from]]),
    to = scaled(samples[[to]]))
}
both <- c(samples$raw, samples$shifted)
all <- rbind(step(steps[1], "raw", "raw", both),
  step(steps[2], "raw", "shifted", both),
  step(steps[3], "shifted", "final", c(samples$shifted, samples$final)))
moved <- subset(all, batch != model$reference & step != steps[1])
centres <- aggregate(cbind(x, to) ~ step + batch + group, all, mean)
labels <- data.frame(x = seq_along(order), batch = order,
  label = ifelse(order == model$reference, "Reference", paste("Batch", order)))
notes <- data.frame(step = factor(steps, steps), note = c(
  "One gene. Its level depends\non the batch.",
  "The estimated batch effect\nis taken out of every count.",
  "Closer up: that estimate may\nbe off, so samples spread around\nnearly the same averages."))

colours <- batch_colours(model$batches)
plot <- ggplot(all) +
  annotate("rect", xmin = 0.54, xmax = 1.46, ymin = -0.07, ymax = 1.07,
    fill = plot_blue, alpha = 0.07) +
  geom_segment(aes(x, from, xend = x, yend = to, colour = batch), moved,
    linewidth = 0.6, alpha = 0.45) +
  geom_point(aes(x, from, colour = batch, shape = group), moved, size = 1.7,
    alpha = 0.6, fill = "white") +
  geom_point(aes(x, to, fill = batch, shape = group), size = 3.1,
    colour = "white", stroke = 0.5) +
  geom_segment(aes(x = x - 0.19, xend = x + 0.19, y = to, yend = to), centres,
    linewidth = 0.9, colour = plot_ink) +
  geom_text(aes(x, -0.16, label = label), labels, family = "Source Sans 3",
    size = 4.8, colour = plot_ink) +
  geom_text(aes(0.54, -0.29, label = note), notes, hjust = 0, vjust = 1,
    family = "Source Sans 3", size = 4.7, lineheight = 1, colour = "#5B6673") +
  facet_wrap(~step) +
  scale_colour_manual(values = colours, aesthetics = c("colour", "fill"),
    guide = "none") +
  scale_shape_manual(values = c(gfp = 21, her2 = 24, egfr = 22, kraswt = 23),
    guide = "none") +
  coord_cartesian(ylim = c(-0.62, 1.07), xlim = c(0.54, 3.46), expand = FALSE,
    clip = "off") +
  theme_void(base_family = "Source Sans 3") +
  theme(panel.spacing = grid::unit(30, "pt"),
    strip.text = element_text(size = 21, face = "bold", colour = plot_ink,
      hjust = 0, margin = margin(b = 12)),
    plot.margin = margin(14, 14, 10, 14))

output <- commandArgs(trailingOnly = TRUE)
ggsave(if (length(output)) output else "man/figures/graphical-abstract.png",
  plot, device = ragg::agg_png, width = 9, height = 4.4, dpi = 180, bg = "white")
