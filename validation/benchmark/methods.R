pinned_source <- function(repository, commit, files) {
  environment <- new.env(parent = globalenv())
  for (file in files) source(download_cached(
    paste("https://raw.githubusercontent.com", repository, commit, file, sep = "/"),
    file.path("validation/.cache/methods", basename(repository), basename(file))),
    environment)
  environment
}

# Eisenberg and Levanon (2013). The site has no https, so the content is checked.
housekeeping_genes <- function() {
  path <- download_cached("http://www.tau.ac.il/~elieis/HKG/HK_genes.txt",
    "validation/.cache/methods/HK_genes.txt")
  stopifnot(tools::md5sum(path) == "3c29a7d8976857b6242b317bf58ba25b")
  trimws(utils::read.delim(path, header = FALSE)[[1]])
}

# Runs a released version of this package in an R process of its own. Its seconds
# include starting R and loading the package.
earlier_version <- function(tag) {
  path <- file.path("validation/.cache/versions", tag)
  if (!file.exists(file.path(path, "DESCRIPTION"))) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    stopifnot(system(sprintf("git archive %s | tar -x -C %s", tag, path)) == 0)
  }
  function(d) {
    file <- tempfile(fileext = ".rds")
    on.exit(unlink(file))
    saveRDS(d, file)
    code <- sprintf(paste("pkgload::load_all('%s', quiet = TRUE); d <- readRDS('%s');",
      "saveRDS(combat_ref_ql(d$counts, d$batch, d$group, verbose = FALSE)@counts, '%s')"),
      path, file, file)
    if (system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(code)),
      stdout = FALSE, stderr = FALSE) != 0) stop(tag, " gave no result")
    list(counts = readRDS(file))
  }
}

# Each method takes a draw and returns `counts`, `log`, or counts with a `model`.
load_methods <- function() {
  ref <- pinned_source("xiaoyu12/Combat-ref",
    "f0c6d3f313e9f1f29de2c8c8f12b98113443be55", c("helper_seq.R", "Combat_ref.R"))
  multi <- pinned_source("julienroyulaval/DESeq2-MultiBatch",
    "7ec9753944f66effc7daea88c5e832d9f2d49689", "R/MultiBatch.R")
  housekeeping <- housekeeping_genes()
  list(
    "ComBat-refQL" = function(d) list(
      counts = combat_ref_ql(d$counts, d$batch, d$group, verbose = FALSE)@counts),
    "ComBat-seq" = function(d)
      list(counts = sva::ComBat_seq(d$counts, d$batch, d$group)),
    "ComBat-ref" = function(d)
      list(counts = ref$ComBat_ref(d$counts, d$batch, d$group)),
    "limma" = function(d) list(log = limma::removeBatchEffect(
      log_cpm_tmm(d$counts), d$batch, design = stats::model.matrix(~ group, d["group"]))),
    "DESeq2-MultiBatch" = function(d) {
      dds <- DESeq2::DESeqDataSetFromMatrix(d$counts,
        data.frame(batch = d$batch, group = d$group), ~ batch + group)
      dds <- DESeq2::DESeq(dds, quiet = TRUE)
      list(counts = multi$MultiBatch(dds, "batch", mode = "reference",
        verbose = FALSE)$adjusted_counts)
    },
    "RUV-III" = function(d) {
      if (is.null(d$extra)) return(NULL)
      n <- ncol(d$counts)
      replicate <- c(colnames(d$counts),
        sub("^[^_]*_(.)_.*", "\\1", colnames(d$extra)))
      corrected <- ruv::RUVIII(t(log_cpm_tmm(cbind(d$counts, d$extra))),
        ruv::replicate.matrix(replicate), d$symbol %in% housekeeping, k = 2)
      list(log = t(corrected)[, seq_len(n)])
    },
    "No correction" = function(d) list(counts = d$counts),
    "Batch in the model" = function(d)
      list(counts = d$counts, model = stats::model.matrix(~ batch + group,
        d[c("batch", "group")]))
  )
}
