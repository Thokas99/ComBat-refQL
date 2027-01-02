# Rscript validation/benchmark/time.R --open-final
# Seconds of ComBat-refQL and ComBat-ref on the muscle data, one core, in turns.
# Nothing else should be running.
stopifnot("--open-final" %in% commandArgs(TRUE))
devtools::load_all(".", quiet = TRUE)
library(edgeR)
source("validation/real_data/common.R")
for (file in c("data", "methods"))
  source(file.path("validation/benchmark", paste0(file, ".R")))
set.seed(1)
draw <- draw_planted(load_muscle(), "balanced", 1, planted = TRUE)
methods <- load_methods()[c("ComBat-refQL", "ComBat-ref")]
seconds <- vapply(0:10, function(round) {
  order <- if (round %% 2) 1:2 else 2:1
  value <- vapply(methods[order], function(method) {
    gc()
    utils::capture.output(time <- system.time(suppressMessages(method(draw))))
    time[["elapsed"]]
  }, 1)
  value[names(methods)]
}, c(1, 1))[, -1] # the first round warms up
cat(nrow(draw$counts), "genes,", ncol(draw$counts), "samples\n")
print(rbind(median = apply(seconds, 1, median), best = apply(seconds, 1, min)))
cat("ComBat-refQL was faster in", sum(seconds[1, ] < seconds[2, ]), "of 10 rounds\n")
