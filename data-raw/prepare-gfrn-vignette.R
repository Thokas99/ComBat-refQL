# Prepare the compact real-data example used by the package documentation and benchmarks.
# The source is the GFRN benchmark derived from GEO GSE83083 and GSE59765.
# This derived object is solely a lightweight reproducible documentation
# example; it is not a replacement for the complete upstream dataset.
# Run this script intentionally from the package root when refreshing the
# bundled object; it is not run during installation, testing, or vignette
# builds. It needs SummarizedExperiment (Bioconductor) to read the source file,
# which the package itself does not depend on.

upstream_commit <- "f0c6d3f313e9f1f29de2c8c8f12b98113443be55"
# Upstream repository: https://github.com/xiaoyu12/Combat-ref
# Upstream file: real_data_application/signature_data.rds
upstream_url <- paste0(
  "https://raw.githubusercontent.com/xiaoyu12/Combat-ref/",
  upstream_commit,
  "/real_data_application/signature_data.rds"
)

source_file <- tempfile(fileext = ".rds")
on.exit(unlink(source_file), add = TRUE)
download.file(upstream_url, source_file, mode = "wb", quiet = TRUE)

source_object <- readRDS(source_file)
metadata <- as.data.frame(SummarizedExperiment::colData(source_object))
counts <- SummarizedExperiment::assay(source_object, "counts")

source_groups <- c(
  "gfp_for_egfr", "gfp18", "gfp30", "her2", "egfr", "kraswt"
)
original_group <- as.character(metadata$group)
selected <- original_group %in% source_groups
group <- original_group[selected]
group[group %in% c("gfp_for_egfr", "gfp18", "gfp30")] <- "gfp"
group <- factor(group, levels = c("gfp", "her2", "egfr", "kraswt"))
batch <- factor(metadata$batch[selected])
counts <- counts[, selected, drop = FALSE]

# Keep reliably observed genes, then take the 1,000 highest mean-count genes.
# This is a neutral support/expression filter, independent of batch-correction
# results, biological contrasts, or visual appearance. Gene IDs break ties
# deterministically.
supported <- rowSums(counts > 0) == ncol(counts)
mean_count <- rowMeans(counts)
eligible <- which(supported)
ordered <- eligible[order(-mean_count[eligible], rownames(counts)[eligible])]
keep <- head(ordered, 1000L)
counts <- counts[keep, , drop = FALSE]

metadata_subset <- metadata[selected, c("batch", "group", "isControl"), drop = FALSE]
metadata_subset$original_group <- original_group[selected]
metadata_subset$group <- group

output <- list(
  counts = counts,
  batch = batch,
  group = group,
  metadata = metadata_subset
)

output_file <- file.path("inst", "extdata", "gfrn-vignette.rds")
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(output, output_file, compress = "xz")

message(
  "Wrote ", output_file, ": ", nrow(counts), " genes x ", ncol(counts),
  " samples; ", length(eligible), " genes passed the support filter."
)
