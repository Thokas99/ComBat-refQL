# Paired differences of variants against stored methods (and "current", if run).
#   Rscript validation/benchmark/prototypes/compare-variants.R out.tsv [...]
new <- do.call(rbind, lapply(commandArgs(TRUE), utils::read.delim))
old <- utils::read.delim("validation/benchmark/results-development.tsv")
all <- rbind(old, new)
all$value <- as.numeric(all$value)
key <- c("test", "level", "draw", "analysis", "measure")
want <- data.frame(test = c("mixture", "planted", "planted", "planted", "noise"),
  measure = c("error", "error", "fdr", "power", "calls"))
bases <- c("current", "ComBat-refQL", "ComBat-ref", "ComBat-seq")
for (name in setdiff(unique(new$method), "current")) for (analysis in c("ql", "trend")) {
  cat("\n==", name, analysis, "== mean, then paired difference (se) to each\n")
  for (k in seq_len(nrow(want))) for (level in unique(new$level)) {
    pick <- function(m) all[all$method == m & all$analysis == analysis &
      all$test == want$test[k] & all$measure == want$measure[k] & all$level == level, ]
    mine <- pick(name)
    mine <- mine[!duplicated(mine$draw), ]
    text <- sprintf("%-8s %-6s %-15s n=%2d %8.3f", want$test[k], want$measure[k],
      level, nrow(mine), mean(mine$value))
    for (base in bases) {
      other <- pick(base)
      other <- other[!duplicated(other$draw), ]
      d <- mine$value - other$value[match(mine$draw, other$draw)]
      d <- d[is.finite(d)]
      if (length(d) > 1) text <- paste0(text, sprintf(" | %s %+.3f (%.3f)",
        base, mean(d), stats::sd(d) / sqrt(length(d))))
    }
    cat(text, "\n")
  }
}
