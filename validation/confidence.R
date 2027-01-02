# Rscript validation/confidence.R
# How often corrections are right at each confidence score: the table in
# vignettes/input-sanity-and-confidence.Rmd. Writes validation/confidence.tsv and
# stops if the table on that page differs.
devtools::load_all(".", quiet = TRUE)
source("validation/real_data/common.R")
source("validation/real_data/gfrn/run.R")

# A correction is right when it is within 1.5-fold of the true batch effect `truth`.
# The median error is a difference in library size, not a batch effect.
score_corrections <- function(counts, batch, group, truth) {
  fit <- suppressWarnings(combat_ref_ql(counts, batch, group, reference = "A",
    verbose = FALSE))
  contrasts <- fit@diagnostics$batch_contrasts
  confidence <- fit@diagnostics$correction_confidence
  error <- contrasts$posterior_delta - truth[match(contrasts$gene, rownames(counts))]
  error <- error - stats::median(error, na.rm = TRUE)
  data.frame(score = confidence$confidence_score[
    match(contrasts$gene, confidence$gene)], right = abs(error) < log(1.5))
}

genes <- 1500L
batch_effects <- list(
  none = function() rep(0, genes),
  small = function() stats::rnorm(genes, 0, 0.15),
  moderate = function() stats::rnorm(genes, 0, 0.4),
  large = function() stats::rnorm(genes, 0, 1),
  sparse = function() ifelse(stats::runif(genes) < 0.05,
    stats::rnorm(genes, 0, 1.5), 0),
  heavy_tailed = function() 0.3 * stats::rt(genes, 3))

# `samples` in the adjusted batch, whose dispersion is `noise` times the reference's.
simulate <- function(effect, samples, seed, noise) {
  set.seed(seed * 100 + samples)
  size <- c(A = max(samples, 4), B = samples)
  batch <- rep(names(size), size)
  group <- unlist(lapply(unname(size), function(n) rep(c("x", "y"), length.out = n)))
  truth <- batch_effects[[effect]]()
  biology <- stats::rnorm(genes, 0, 0.3)
  mu <- stats::rlnorm(genes, 3, 1.6) *
    exp(outer(truth, batch == "B") + outer(biology, group == "y"))
  dispersion <- stats::rlnorm(genes, log(0.15), 0.6) %o%
    ifelse(batch == "B", noise, 1)
  counts <- matrix(stats::rnbinom(length(mu), mu = mu, size = 1 / dispersion), genes,
    dimnames = list(paste0("g", seq_len(genes)), paste0("s", seq_along(batch))))
  score_corrections(counts, batch, group, truth)
}

# The GFRN controls of one batch, split in two. Thinning the counts of one half or the
# other adds a known batch effect.
gfrn <- load_gfrn()
gfrn <- prepare_validation(gfrn$counts, gfrn$batch, gfrn$group)
cells <- table(gfrn$batch, gfrn$group)
largest <- which(cells == max(cells), arr.ind = TRUE)[1, ]
controls <- gfrn$counts[, gfrn$batch == rownames(cells)[largest[1]] &
  gfrn$group == colnames(cells)[largest[2]]]
controls <- controls[rowMeans(controls) > 1, ]
plant <- function(seed) {
  set.seed(seed)
  n <- ncol(controls)
  adjusted <- seq_len(n) %in% sample(n, n %/% 2)
  truth <- stats::rnorm(nrow(controls), 0, 0.5)
  counts <- controls
  thin <- function(x, effect) stats::rbinom(length(x), x, exp(pmin(effect, 0)))
  counts[, adjusted] <- thin(controls[, adjusted], truth)
  counts[, !adjusted] <- thin(controls[, !adjusted], -truth)
  storage.mode(counts) <- "double"
  score_corrections(counts, ifelse(adjusted, "B", "A"), NULL, truth)
}

cores <- max(1L, parallel::detectCores())
plan <- expand.grid(effect = names(batch_effects), samples = c(1, 2, 3, 6, 15),
  seed = 1:2, noise = c(1, 2.5), stringsAsFactors = FALSE)
scored <- list(
  simulations = parallel::mcmapply(simulate, plan$effect, plan$samples, plan$seed,
    plan$noise, SIMPLIFY = FALSE, mc.cores = cores),
  GFRN = parallel::mclapply(1:12, plant, mc.cores = cores))

bins <- c("0 to 0.25", "0.25 to 0.50", "0.50 to 0.75", "0.75 to 0.90", "above 0.90")
results <- do.call(rbind, lapply(names(scored), function(data) {
  stopifnot(vapply(scored[[data]], is.data.frame, NA))
  x <- stats::na.omit(do.call(rbind, scored[[data]]))
  bin <- cut(x$score, c(0, 0.25, 0.5, 0.75, 0.9, 1), bins, include.lowest = TRUE)
  data.frame(data, score = bins, genes = as.vector(table(bin)),
    mean_score = signif(as.vector(tapply(x$score, bin, mean)), 4),
    right = signif(as.vector(tapply(x$right, bin, mean)), 4))
}))
utils::write.table(results, "validation/confidence.tsv", sep = "\t", quote = FALSE,
  row.names = FALSE)
print(results, row.names = FALSE)

page <- readLines("vignettes/input-sanity-and-confidence.Rmd")
for (bin in bins[-1]) {
  shown <- grep(paste0("^\\| ", bin, " \\|"), page, value = TRUE)
  stopifnot(length(shown) == 1L)
  cell <- trimws(strsplit(shown, "|", fixed = TRUE)[[1]][3:4])
  digits <- ifelse(grepl(".", cell, fixed = TRUE), 1, 0)
  now <- sprintf("%.*f%%", digits, 100 * results$right[results$score == bin])
  if (!identical(cell, now)) stop("The page shows ", toString(cell), " for scores ", bin,
    ", but it is now ", toString(now), ".")
}
