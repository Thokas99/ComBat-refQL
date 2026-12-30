# Usage, from the package root: Rscript benchmarks/run.R baseline|compare [case]
# REFQL_NTHREADS sets `nthreads` for the edgeR QL fits (default 1).

arguments <- commandArgs(trailingOnly = TRUE)
mode <- arguments[1L]
only <- arguments[-1L]
baseline_file <- file.path("benchmarks", ".cache", "baseline.rds")
nthreads <- as.numeric(Sys.getenv("REFQL_NTHREADS", "1"))
real_cases <- c("gfrn_full", "nasa")
case_names <- c("gfrn", "small", "medium", "large", real_cases)

if (!mode %in% c("baseline", "compare") || length(only) > 1L ||
    !all(only %in% case_names))
  stop("Usage: Rscript benchmarks/run.R baseline|compare [",
    paste(case_names, collapse = "|"), "]", call. = FALSE)
selected_cases <- if (length(only)) only else case_names

# A run of all cases starts from nothing, so that cases it does not reach are
# missing from the saved file instead of being left over from an earlier run.
refresh_all <- mode == "baseline" && !length(only)
baseline <- if (!refresh_all && file.exists(baseline_file))
  readRDS(baseline_file) else list()
if (mode == "compare") {
  missing_cases <- setdiff(selected_cases, names(baseline))
  if (length(missing_cases))
    stop("No saved baseline for: ", paste(missing_cases, collapse = ", "),
      ". Run `Rscript benchmarks/run.R baseline` first.", call. = FALSE)
}

# A future native backend must not be timed as a debug build.
suppressMessages(pkgload::load_all(".", quiet = TRUE, recompile = TRUE,
  debug = FALSE))
source("validation/real_data/common.R")
source("validation/real_data/gfrn/run.R")
source("validation/real_data/nasa/run.R")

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
  large = function() simulate(20000, 48, 4, seed = 3),
  gfrn_full = function() do.call(prepare_validation, load_gfrn()),
  nasa = function() do.call(prepare_validation, load_nasa())
)

fit_case <- function(data) combat_ref_ql(data$counts, data$batch, data$group,
  verbose = FALSE, nthreads = nthreads)

git <- function(...) system2("git", c(...), stdout = TRUE)

describe_environment <- function() {
  cpu <- if (file.exists("/proc/cpuinfo"))
    grep("^model name", readLines("/proc/cpuinfo"), value = TRUE)
  threads <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS")
  c(commit = git("rev-parse", "HEAD"),
    dirty = as.character(length(git("status", "--porcelain")) > 0),
    R = as.character(getRversion()),
    edgeR = as.character(utils::packageVersion("edgeR")),
    limma = as.character(utils::packageVersion("limma")),
    BLAS = extSoftVersion()[["BLAS"]],
    CPU = if (length(cpu)) sub(".*:\\s*", "", cpu[1L]) else "unknown",
    cores = as.character(parallel::detectCores()),
    REFQL_NTHREADS = as.character(nthreads),
    stats::setNames(Sys.getenv(threads, unset = "unset"), threads))
}
current_environment <- describe_environment()
cat("Environment:\n")
cat(sprintf("  %-22s %s\n", names(current_environment), current_environment),
  sep = "")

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
  # Elapsed times differ between runs, so they are not part of the results.
  diagnostics <- fit@diagnostics
  diagnostics$timing <- NULL
  diagnostics$mapping$seconds <- NULL
  reference <- fit@specification$reference_batch
  in_reference <- data$batch == reference
  # A change that drops genes or samples must still reach the parity report.
  same_shape <- identical(dim(fit@counts), dim(data$counts))
  list(
    environment = current_environment,
    seconds = c(stats::setNames(timing$seconds, timing$stage), wall = wall),
    counts = fit@counts,
    reference = reference,
    reference_invariant = same_shape &&
      all(fit@counts[, in_reference] == data$counts[, in_reference]),
    integer_counts = all(is.finite(fit@counts) & fit@counts >= 0 &
      fit@counts == round(fit@counts)),
    samples = fit@samples,
    specification = fit@specification,
    model = fit@model,
    gene_status = fit@gene_status,
    diagnostics = diagnostics,
    alignment = if (name %in% real_cases && same_shape) cbind(
      raw = alignment_metrics(data$counts, data$batch, data$group),
      adjusted = alignment_metrics(fit@counts, data$batch, data$group))
  )
}

sorted_attributes <- function(x) {
  found <- attributes(x)
  found[order(as.character(names(found)))]
}

# Elementwise: absolute difference below magnitude 1, relative above it.
agrees <- function(a, b, tolerance = 1e-10) {
  if (!identical(typeof(a), typeof(b)) || length(a) != length(b) ||
      !identical(sorted_attributes(a), sorted_attributes(b)))
    return(FALSE)
  if (is.list(a))
    return(all(vapply(seq_along(a), function(i) agrees(a[[i]], b[[i]]),
      logical(1))))
  if (!is.double(a)) return(identical(a, b))
  identical(is.na(a), is.na(b)) && identical(is.nan(a), is.nan(b)) &&
    all(a == b | (is.finite(a) & abs(a - b) <= tolerance * pmax(1, abs(a))),
      na.rm = TRUE)
}

# Largest difference between matching numbers, on the scale agrees() uses. Zero
# when the difference is not in the numbers, such as a changed label or shape.
largest_difference <- function(a, b) {
  if (length(a) != length(b)) return(0)
  if (is.list(a) && is.list(b))
    return(max(0, unlist(Map(largest_difference, a, b))))
  if (!is.numeric(a) || !is.numeric(b)) return(0)
  difference <- abs(a - b) / pmax(1, abs(a))
  max(0, difference[which(a != b)], na.rm = TRUE)
}

count_changed <- function(a, b)
  sum(is.na(a) != is.na(b) | (!is.na(a) & !is.na(b) & a != b))

# Printed for every compared case, whether or not it passes. Values that need
# matching genes or rows are NA when those differ.
print_parity <- function(saved, result) {
  same <- identical(dim(saved$counts), dim(result$counts)) &&
    identical(dimnames(saved$counts), dimnames(result$counts))
  change <- if (same) abs(result$counts - saved$counts) else NA
  status <- function(x, column) if (same) x$gene_status[[column]] else NA
  old <- saved$diagnostics$correction_confidence
  new <- result$diagnostics$correction_confidence
  score <- NA
  if (identical(old[c("gene", "source_batch")], new[c("gene", "source_batch")])) {
    score <- abs(new$confidence_score - old$confidence_score)
    score[is.na(old$confidence_score) & is.na(new$confidence_score)] <- 0
  }
  report <- c(
    "reference batch, before -> after" =
      paste(saved$reference, "->", result$reference),
    "same dimensions and identifiers" = same,
    "reference batch counts unchanged" = result$reference_invariant,
    "valid integer counts" = result$integer_counts,
    "changed counts" = sum(change != 0),
    "largest count change" = max(change),
    "genes with changed status" = if (same) count_changed(
      status(saved, "status"), status(result, "status")) else NA,
    "genes with changed confidence label" = if (same) count_changed(
      status(saved, "confidence_label"),
      status(result, "confidence_label")) else NA,
    "largest confidence score difference" = max(score)
  )
  cat(sprintf("  %-36s %s\n", names(report), report), sep = "")
  if (is.null(saved$alignment) || is.null(result$alignment))
    return(invisible())
  cat(sprintf("  %-56s %10s %10s\n", "alignment metric", "before", "after"))
  for (kind in colnames(result$alignment))
    cat(sprintf("  %-56s %10.7f %10.7f\n",
      paste(kind, rownames(result$alignment)), saved$alignment[, kind],
      result$alignment[, kind]), sep = "")
}

# The other slots and every diagnostic table, compared by the same rule.
tables <- function(x)
  c(x[c("samples", "specification", "model", "gene_status")], x$diagnostics)

failures <- character()
for (name in selected_cases) {
  result <- run_case(name)
  cat(sprintf("\n%s: %d genes x %d samples\n", name, nrow(result$counts),
    ncol(result$counts)))
  if (mode == "baseline") {
    cat(sprintf("  %-20s %9.3f s\n", names(result$seconds), result$seconds),
      sep = "")
    baseline[[name]] <- result
    dir.create(dirname(baseline_file), showWarnings = FALSE, recursive = TRUE)
    saveRDS(baseline, baseline_file)
    next
  }
  saved <- baseline[[name]]
  # The commit and dirty flag are expected to change between the two runs.
  fields <- setdiff(names(result$environment), c("commit", "dirty"))
  # An older baseline can lack a field.
  old <- stats::setNames(saved$environment[fields], fields)
  old[is.na(old)] <- "not recorded"
  moved <- fields[result$environment[fields] != old]
  cat(sprintf("  baseline commit %s, dirty %s\n",
    saved$environment[["commit"]], saved$environment[["dirty"]]))
  if (length(moved))
    cat(sprintf("  WARNING: %s differs: %s -> %s\n", moved,
      old[moved], result$environment[moved]), sep = "")
  stages <- union(names(result$seconds), names(saved$seconds))
  stages <- c(setdiff(stages, c("total", "wall")), "total", "wall")
  before <- saved$seconds[stages]
  after <- result$seconds[stages]
  cat(sprintf("  %-20s %9s %9s %9s\n", "stage", "before", "after", "speed-up"))
  cat(sprintf("  %-20s %9.3f %9.3f %9.2f\n", stages, before, after,
    before / after), sep = "")
  print_parity(saved, result)
  before <- tables(saved)
  after <- tables(result)
  checked <- union(names(before), names(after))
  failed <- checked[!vapply(checked, function(table)
    agrees(before[[table]], after[[table]]), logical(1))]
  described <- vapply(failed, function(table) {
    size <- largest_difference(before[[table]], after[[table]])
    if (size > 0) sprintf("%s (largest difference %.2g)", table, size) else table
  }, character(1))
  different <- c(
    if (!identical(result$counts, saved$counts)) "adjusted counts",
    if (!result$reference_invariant) "reference batch counts",
    if (!result$integer_counts) "integer counts",
    described
  )
  if (length(different))
    failures <- c(failures, paste0(name, ": ", paste(different, collapse = ", ")))
}

if (mode == "baseline") {
  cat("\nSaved", baseline_file, "\n")
} else if (length(failures)) {
  cat("\nFAILED, results differ from the baseline:\n",
    paste0("  ", failures, "\n"), sep = "")
  quit(status = 1L)
} else {
  cat("\nOK: results agree with the baseline.\n")
}
