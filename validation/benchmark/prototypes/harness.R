# Scores variants of the method on development draws, with the seeds of run.R.
#   Rscript validation/benchmark/prototypes/harness.R out.tsv 1:4 name[,name]
# A variant is a function in prototypes/variants.R that takes a draw and returns
# adjusted counts. Rscript .../compare-variants.R out.tsv summarises.
suppressMessages(devtools::load_all(".", quiet = TRUE))
library(edgeR)
source("validation/real_data/common.R")
source("validation/real_data/gfrn/run.R")
for (file in c("score", "data"))
  source(file.path("validation/benchmark", paste0(file, ".R")))
source("validation/benchmark/prototypes/variants.R")
args <- commandArgs(TRUE)
draws <- eval(parse(text = args[2]))
names <- strsplit(args[3], ",")[[1]]
levels <- c("balanced", "lopsided", "nearly_tangled")
seqc <- load_seqc(sites$development)
truth <- truth_seqc(seqc)
controls <- load_controls("development")
for (level in levels) for (i in draws) for (test in c("mixture", "planted", "noise")) {
  set.seed(1000 * match(level, names(levels_of_overlap)) + i)
  draw <- if (test == "mixture") draw_seqc(seqc, truth, level, i) else
    draw_planted(controls, level, i, test == "planted")
  for (name in names) {
    set.seed(i)
    seconds <- system.time(counts <- suppressWarnings(suppressMessages(
      variants[[name]](draw))))[["elapsed"]]
    rows <- rbind(score_output(list(counts = counts), draw),
      data.frame(analysis = "", measure = "seconds", value = seconds))
    utils::write.table(data.frame(role = "development", test, level, draw = i,
      method = name, rows), args[1], sep = "\t", quote = FALSE,
      row.names = FALSE, col.names = !file.exists(args[1]), append = file.exists(args[1]))
  }
  message(level, " ", i, " ", test)
}
