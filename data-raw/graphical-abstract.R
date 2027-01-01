# Draws man/figures/graphical-abstract.png. The points are made up: it is a drawing.
library(ggplot2)
out <- c(commandArgs(TRUE), "man/figures/graphical-abstract.png")[1]
ink <- "#1b2430"; grey <- "#5b6673"
colours <- c("Batch 1" = "#D55E00", Reference = "#0072B2", "Batch 2" = "#009E73")
shapes <- c(A = 21, B = 22, C = 24)
steps <- c("Start from raw counts", "Estimate each batch effect\nand its uncertainty",
  "Move every batch into\nthe reference space", "Keep the uncertainty\nas extra spread")
goal <- data.frame(group = names(shapes), gx = c(2.35, 6.8, 4.2), gy = c(2.45, 3.15, 6.85))
# The method: one batch effect per gene, the same in every group. Removing it moves a
# batch; widening then scales the distance of each sample to its group average.
move <- data.frame(batch = names(colours), dx = c(0.45, 0, 2.15), dy = c(1.9, 0, 0.4))
widen <- 1.65
centre <- merge(goal, move)
centre$x <- centre$gx + centre$dx
centre$y <- centre$gy + centre$dy
# Five samples per batch around their average, nudged until none hides another.
set.seed(1)
batches <- rep(names(colours), each = 5)
score <- function(xy) {
  wide <- xy * ifelse(batches == "Reference", 1, widen)
  raw <- xy + as.matrix(move[match(batches, move$batch), c("dx", "dy")])
  min(stats::dist(raw) / 0.42, stats::dist(xy) / 0.42, stats::dist(wide) / 0.5,
    0.95 / sqrt(rowSums(xy^2)))
}
place <- function() {
  keep <- matrix(rnorm(2 * length(batches), 0, 0.5), ncol = 2)
  for (size in rep(seq(0.4, 0.02, length.out = 300), each = 12)) {
    try <- keep + rnorm(length(keep), 0, size) * (runif(length(batches)) < 0.3)
    try <- try - apply(try, 2, stats::ave, batches)
    if (score(try) > score(keep)) keep <- try
  }
  data.frame(batch = batches, ox = keep[, 1], oy = keep[, 2])
}
points <- do.call(rbind, lapply(names(shapes), function(g) cbind(group = g, place())))
points <- merge(points, centre)
source <- points$batch != "Reference"
points$x <- points$x + points$ox
points$y <- points$y + points$oy
shifted <- transform(points, x = gx + ox, y = gy + oy)
final <- transform(points, x = gx + ox * ifelse(source, widen, 1),
  y = gy + oy * ifelse(source, widen, 1))
stopifnot(all.equal(final[!source, c("x", "y")], points[!source, c("x", "y")]))
at <- function(d, i) transform(d, step = factor(steps[i], steps))
halo <- do.call(rbind, lapply(c(2.05, 1.55, 1.05), function(r) merge(goal, data.frame(r = r))))
circle <- function(d, r) do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
  a <- seq(0, 2 * pi, length.out = 60)
  data.frame(d[i, ], cx = d$x[i] + r[i] * cos(a), cy = d$y[i] + r[i] * sin(a), id = i,
    row.names = NULL)
}))
halo <- circle(transform(halo, x = gx, y = gy), halo$r)
effect <- centre[centre$batch != "Reference", ]
doubt <- circle(effect, rep(0.85, nrow(effect)))
# Arrows stop before they hide the points.
long <- sqrt(effect$dx^2 + effect$dy^2)
effect$ex <- effect$gx + effect$dx * 1.25 / long
effect$ey <- effect$gy + effect$dy * 1.25 / long
mark <- function(d, size = 2.9, alpha = 1, line = "white") geom_point(aes(x, y, fill = batch,
  shape = group), d, size = size, alpha = alpha, colour = line, stroke = 0.35)
plot <- ggplot() +
  geom_polygon(aes(cx, cy, group = id), rbind(at(halo, 1), at(halo, 2), at(halo, 3),
    at(halo, 4)), fill = colours[["Reference"]], alpha = 0.08) +
  geom_polygon(aes(cx, cy, group = id, fill = batch), at(doubt, 2), alpha = 0.22,
    show.legend = FALSE) +
  geom_segment(aes(x, y, xend = gx, yend = gy, colour = batch), at(effect, 2),
    linewidth = 0.9, show.legend = FALSE) +
  mark(at(points, 1)) + mark(at(points, 2), alpha = 0.22) +
  mark(at(centre, 2), 4.4) +
  mark(at(points[source, ], 3), alpha = 0.22) + mark(at(shifted, 3)) +
  geom_segment(aes(x, y, xend = ex, yend = ey, colour = batch), at(effect, 3),
    linewidth = 0.9, arrow = arrow(length = unit(2.2, "mm"), type = "closed"),
    show.legend = FALSE) +
  mark(at(final, 4)) +
  facet_wrap(~step, nrow = 1, strip.position = "bottom") +
  scale_fill_manual(NULL, values = colours, breaks = names(colours)) +
  scale_colour_manual(values = colours) +
  scale_shape_manual(NULL, values = shapes, labels = paste("Group", names(shapes))) +
  guides(fill = guide_legend(order = 1, override.aes = list(shape = 21, size = 4)),
    shape = guide_legend(order = 2, override.aes = list(fill = grey, size = 4))) +
  labs(x = NULL, y = "Counts of gene 2 (log scale)") +
  theme_void(base_family = "Source Sans 3", base_size = 15) +
  theme(panel.border = element_rect(colour = "#aab3bd", fill = NA, linewidth = 0.5),
    panel.spacing = unit(5, "mm"), legend.position = "top", legend.box = "horizontal",
    legend.spacing.x = unit(12, "mm"), legend.text = element_text(colour = ink, size = 14),
    legend.margin = margin(b = 8), axis.title.y = element_text(angle = 90, colour = grey,
      size = 12, margin = margin(r = 6)),
    strip.text = element_text(colour = ink, size = 14, lineheight = 1.05, vjust = 1,
      margin = margin(t = 30)),
    plot.margin = margin(10, 12, 12, 10), plot.background = element_rect("white", NA)) +
  geom_text(aes(x, y, label = label), data.frame(x = 7, y = 0.7, label = "Reference space",
    step = factor(steps[c(1, 4)], steps)), family = "Source Sans 3", size = 12 / .pt,
    colour = colours[["Reference"]]) +
  geom_text(aes(x, y, label = label), data.frame(x = 5.4, y = -0.5,
    label = "Counts of gene 1 (log scale)", step = factor(steps[1], steps)),
    family = "Source Sans 3", size = 12 / .pt, colour = grey) +
  coord_equal(xlim = c(0.2, 10.6), ylim = c(0.2, 10.6), expand = FALSE, clip = "off")
ggsave(out, plot, width = 11.4, height = 4.5, dpi = 200, device = ragg::agg_png)
