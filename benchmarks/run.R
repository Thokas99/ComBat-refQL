# Usage, from the package root: Rscript benchmarks/run.R baseline|compare [case]

arguments <- commandArgs(trailingOnly = TRUE)
mode <- arguments[1L]
only <- arguments[-1L]
baseline_file <- file.path("benchmarks", ".cache", "baseline.rds")
case_names <- c("gfrn", "small", "medium", "large")

if (!mode %in% c("baseline", "compare") || length(only) > 1L ||
    !all(only %in% case_names))
  stop("Usage: Rscript benchmarks/run.R baseline|compare [",
    paste(case_names, collapse = "|"), "]", call. = FALSE)
selected_cases <- if (length(only)) only else case_names

baseline <- if (file.exists(baseline_file)) readRDS(baseline_file) else list()
if (mode == "compare") {
  missing_cases <- setdiff(selected_cases, names(baseline))
  if (length(missing_cases))
    stop("No saved baseline for: ", paste(missing_cases, collapse = ", "),
      ". Run `Rscript benchmarks/run.R baseline` first.", call. = FALSE)
}

suppressMessages(devtools::load_all(".", quiet = TRUE))

simulate <- function(genes, samples, batches, seed) {
  set.seed(seed)
  batch <- factor(rep(seq_len(batches), each = samples / batches))
  group <- factor(rep(c("control", "treated"), length.out = samples))
  effect <- matrix(exp(stats::rnorm(genes * batches, 0, 0.3)), genes)[, batch]
  mu <- stats::rgamma(genes, shape = 1, rate = 0.02) * effect
  size <- rep(seq(10, 4, length.out = batches)[batch], each = genes)
  counts <- matrix(stats::rnbinom(genes * samples, mu = mu, size = size), genes,
    dimnames = list(paste0("g", seq_len(genes)), paste0("s", seq_len(samples))))
  list(counts = counts, batch = batch, group = group)
}

cases <- list(
  gfrn = function() readRDS("inst/extdata/gfrn-vignette.rds"),
  small = function() simulate(2000, 24, 2, seed = 1),
  medium = function() simulate(10000, 48, 4, seed = 2),
  large = function() simulate(20000, 48, 4, seed = 3)
)

fit_case <- function(data) combat_ref_ql(data$counts, data$batch, data$group,
  verbose = FALSE)

# Untimed, so that loading edgeR and friends is not charged to the first case.
invisible(fit_case(simulate(200, 8, 2, seed = 0)))

run_case <- function(name) {
  data <- cases[[name]]()
  # Timed three times; the run with the lowest wall time is kept.
  wall <- Inf
  for (i in 1:3) {
    gc()
    elapsed <- system.time(candidate <- fit_case(data))[["elapsed"]]
    if (elapsed < wall) {
      wall <- elapsed
      fit <- candidate
    }
  }
  timing <- fit@diagnostics$timing
  list(
    seconds = c(stats::setNames(timing$seconds, timing$stage), wall = wall),
    counts = fit@counts,
    model = fit@model,
    batch_contrasts = fit@diagnostics$batch_contrasts,
    gene_status = fit@gene_status,
    correction_confidence = fit@diagnostics$correction_confidence
  )
}

# Elementwise: absolute difference below magnitude 1, relative above it.
agrees <- function(a, b, tolerance = 1e-10) {
  if (is.list(a))
    return(is.list(b) && identical(names(a), names(b)) && length(a) == length(b) &&
      all(vapply(seq_along(a), function(i) agrees(a[[i]], b[[i]]), logical(1))))
  if (!is.numeric(a)) return(identical(a, b))
  identical(typeof(a), typeof(b)) && length(a) == length(b) &&
    identical(attributes(a), attributes(b)) && identical(is.na(a), is.na(b)) &&
    all(a == b | (is.finite(a) & abs(a - b) <= tolerance * pmax(1, abs(a))),
      na.rm = TRUE)
}

failures <- character()
for (name in selected_cases) {
  result <- run_case(name)
  cat(sprintf("\n%s: %d genes x %d samples\n", name, nrow(result$counts),
    ncol(result$counts)))
  if (mode == "baseline") {
    cat(sprintf("  %-20s %9.3f s\n", names(result$seconds), result$seconds),
      sep = "")
    baseline[[name]] <- result
    next
  }
  saved <- baseline[[name]]
  stages <- union(names(result$seconds), names(saved$seconds))
  stages <- c(setdiff(stages, c("total", "wall")), "total", "wall")
  before <- saved$seconds[stages]
  after <- result$seconds[stages]
  cat(sprintf("  %-20s %9s %9s %9s\n", "stage", "before", "after", "speed-up"))
  cat(sprintf("  %-20s %9.3f %9.3f %9.2f\n", stages, before, after,
    before / after), sep = "")
  different <- c(
    if (!identical(result$counts, saved$counts)) "adjusted counts",
    if (!agrees(saved$model, result$model)) "model",
    if (!agrees(saved$batch_contrasts, result$batch_contrasts)) "batch contrasts",
    if (!agrees(saved$gene_status, result$gene_status)) "gene status",
    if (!agrees(saved$correction_confidence, result$correction_confidence))
      "correction confidence"
  )
  if (length(different))
    failures <- c(failures, paste0(name, ": ", paste(different, collapse = ", ")))
}

if (mode == "baseline") {
  dir.create(dirname(baseline_file), showWarnings = FALSE, recursive = TRUE)
  saveRDS(baseline, baseline_file)
  cat("\nSaved", baseline_file, "\n")
} else if (length(failures)) {
  cat("\nFAILED, results differ from the baseline:\n",
    paste0("  ", failures, "\n"), sep = "")
  quit(status = 1L)
} else {
  cat("\nOK: results agree with the baseline.\n")
}
