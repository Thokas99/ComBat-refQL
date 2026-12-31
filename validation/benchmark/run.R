# Rscript validation/benchmark/run.R check|development|final [--open-final]
# Finished draws are kept in validation/.cache/benchmark/, so an interrupted run
# continues. Delete that folder after changing a method.
devtools::load_all(".", quiet = TRUE)
library(edgeR) # ComBat-ref calls edgeR without naming it
source("validation/real_data/common.R")
source("validation/real_data/gfrn/run.R")
source("validation/real_data/nasa/run.R")
for (file in c("score", "check", "data", "methods"))
  source(file.path("validation/benchmark", paste0(file, ".R")))

arguments <- commandArgs(TRUE)
role <- match.arg(arguments[1], c("check", "development", "final"))
run_check()
if (role == "check") quit()
if (role == "final" && !"--open-final" %in% arguments)
  stop("The final data is opened once, when the new method is frozen. ",
    "See the rules in validation/benchmark/DESIGN.md.")

methods <- load_methods()
seqc <- load_seqc(sites[[role]])
truth <- truth_seqc(seqc)
message("truth check: ", paste(names(check_truth(seqc, truth)),
  round(check_truth(seqc, truth), 3), collapse = ", "))
controls <- load_controls(role)

plan <- expand.grid(test = c("mixture", "planted", "noise"),
  level = names(levels_of_overlap), i = 1:30, stringsAsFactors = FALSE)
# A fully tangled mixture always uses the same libraries: one draw per rotation.
plan <- plan[!(plan$test == "mixture" & plan$level == "fully_tangled" & plan$i > 3), ]

run_draw <- function(test, level, i) {
  # Planted and noise draws share a seed, so they share the split.
  set.seed(1000 * match(level, names(levels_of_overlap)) + i)
  draw <- if (test == "mixture") draw_seqc(seqc, truth, level, i) else
    draw_planted(controls, level, i, test == "planted")
  rows <- lapply(names(methods), function(name) {
    set.seed(i)
    seconds <- NA
    scored <- tryCatch(suppressWarnings(suppressMessages({
      utils::capture.output(
        seconds <- system.time(output <- methods[[name]](draw))[["elapsed"]])
      if (is.null(output)) return(NULL)
      rbind(score_output(output, draw),
        data.frame(analysis = "", measure = "seconds", value = seconds))
    })), error = function(error) data.frame(analysis = "", measure =
      paste("refused:", gsub("\\s+", " ", conditionMessage(error))), value = NA))
    if (is.null(scored)) NULL else
      data.frame(role, test, level, draw = i, method = name, scored)
  })
  do.call(rbind, rows)
}

folder <- file.path("validation/.cache/benchmark", role)
dir.create(folder, recursive = TRUE, showWarnings = FALSE)
paths <- file.path(folder, paste0(plan$test, "-", plan$level, "-", plan$i, ".rds"))
failed <- parallel::mclapply(which(!file.exists(paths)), function(k) {
  result <- do.call(run_draw, plan[k, ])
  partial <- paste0(paths[k], ".partial")
  saveRDS(result, partial)
  file.rename(partial, paths[k])
}, mc.cores = max(1L, parallel::detectCores()), mc.preschedule = FALSE)
if (!all(file.exists(paths))) {
  print(unique(Filter(function(x) inherits(x, "try-error"), failed)))
  stop("Some draws failed; run again to retry them.")
}

results <- do.call(rbind, lapply(paths, readRDS))
results$value <- signif(results$value, 6)
utils::write.table(results, file.path("validation/benchmark",
  paste0("results-", role, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(sub("[[:space:]]+$", "", utils::capture.output(utils::sessionInfo())),
  file.path("validation/benchmark", paste0("session-", role, ".txt")))
