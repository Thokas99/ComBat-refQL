# Rscript validation/benchmark/compare.R development|final|second|third|fourth [other method] [ql|trend]
# Paired differences between ComBat-refQL and another method, ComBat-ref unless
# named. A measure is won or lost when the 95% t interval excludes zero.
arguments <- commandArgs(TRUE)
arguments <- c(arguments, c("development", "ComBat-ref", "ql")[-seq_along(arguments)])
x <- utils::read.delim(sprintf("validation/benchmark/results-%s.tsv", arguments[1]),
  quote = "")
x <- x[x$analysis == arguments[3], ]
measures <- list(c("mixture", "error"), c("planted", "error"), c("planted", "fdr"),
  c("planted", "power"), c("noise", "calls"))
rows <- list()
for (level in c("balanced", "lopsided", "nearly_tangled")) for (m in measures) {
  part <- x[x$level == level & x$test == m[1] & x$measure == m[2], ]
  if (!nrow(part)) next
  pair <- merge(part[part$method == "ComBat-refQL", c("draw", "value")],
    part[part$method == arguments[2], c("draw", "value")], by = "draw")
  interval <- stats::t.test(pair$value.x, pair$value.y, paired = TRUE)$conf.int
  better <- if (m[2] == "power") interval[1] > 0 else interval[2] < 0
  worse <- if (m[2] == "power") interval[2] < 0 else interval[1] > 0
  rows[[length(rows) + 1]] <- data.frame(level, test = m[1], measure = m[2],
    draws = nrow(pair), ours = mean(pair$value.x), other = mean(pair$value.y),
    lower = interval[1], upper = interval[2],
    result = if (isTRUE(better)) "won" else if (isTRUE(worse)) "lost" else "no clear difference")
}
rows <- do.call(rbind, rows)
rows[5:8] <- signif(rows[5:8], 3)
print(rows, row.names = FALSE)
