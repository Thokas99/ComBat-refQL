load_nasa <- function() {
  url <- paste0("https://raw.githubusercontent.com/xiaoyu12/Combat-ref/",
    "f0c6d3f313e9f1f29de2c8c8f12b98113443be55/nasa_data/nasa.RData")
  environment <- new.env(parent = emptyenv())
  load(download_cached(url, "validation/.cache/nasa/nasa.RData"),
    envir = environment)
  metadata <- environment$data_list
  selected <- metadata$Dataset.Accession..OSD.GLDS. != "GLDS_168"
  batch <- interaction(metadata$Dataset.Accession..OSD.GLDS., metadata$Mission,
    drop = TRUE, sep = "_")
  list(counts = as.matrix(environment$data[, selected, drop = FALSE]),
    batch = batch[selected], group = metadata$Condition[selected])
}

run_nasa <- function() {
  data <- load_nasa()
  run_validation(data$counts, data$batch, data$group, "NASA GeneLab")
}
