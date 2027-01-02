# Rscript validation/real_data/compare_alignment.R
# Alignment of ComBat-refQL, with and without its extra spread, and of ComBat-ref.
devtools::load_all(".", quiet = TRUE)
library(edgeR) # ComBat-ref calls edgeR without naming it
for (file in c("real_data/common", "real_data/gfrn/run", "real_data/nasa/run",
  "benchmark/methods")) source(sprintf("validation/%s.R", file))
combat_ref <- load_methods()[["ComBat-ref"]]
for (data in list(load_gfrn(), load_nasa())) {
  data <- prepare_validation(data$counts, data$batch, data$group)
  plain <- combat_fit(combat_prepare(data$counts, data$batch, data$group,
    verbose = FALSE), verbose = FALSE)
  plain$uncertainty[] <- 0
  utils::capture.output(ref <- combat_ref(data)$counts)
  counts <- list(raw = data$counts, "ComBat-refQL" = combat_ref_ql(data$counts,
    data$batch, data$group, verbose = FALSE)@counts,
    "ComBat-refQL without extra spread" = combat_adjust(plain, verbose = FALSE)@counts,
    "ComBat-ref" = ref)
  print(signif(t(vapply(counts, alignment_metrics, numeric(3), data$batch,
    data$group)), 3))
}
