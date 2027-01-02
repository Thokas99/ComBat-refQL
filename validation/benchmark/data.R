levels_of_overlap <- list(balanced = c(1/2, 1/2, 1/2), lopsided = c(3/4, 1/4, 1/2),
  nearly_tangled = c(1, 0, 1/2), fully_tangled = c(1, 0, 1))

sites <- list(development = c("AGR", "CNL", "MAY"), final = c("BGI", "COH", "NVS"),
  second = c("NWU", "PSU", "SQW"))

seqc_file <- function(name) {
  folder <- "validation/.cache/seqc"
  path <- file.path(folder, "seqc/data", name)
  if (!file.exists(path)) {
    archive <- download_cached(paste0("https://bioconductor.org/packages/3.24/",
      "data/experiment/src/contrib/seqc_1.48.0.tar.gz"),
      file.path(folder, "seqc_1.48.0.tar.gz"))
    utils::untar(archive, file.path("seqc/data", name), exdir = folder)
  }
  environment <- new.env(parent = emptyenv())
  environment[[load(path, environment)]]
}

# One column per library: lanes and flow cells are summed. Library 5 was
# prepared by the vendor, not by the site.
load_seqc <- function(sites) {
  # The sites of the second final test used SOLiD sequencers, the others Illumina.
  platform <- ifelse(sites %in% c("NWU", "PSU", "SQW"), "LIF", "ILM")
  tables <- lapply(paste0(platform, "_refseq_gene_", sites, ".rda"), seqc_file)
  keep <- !as.logical(tables[[1]]$IsERCC)
  counts <- lapply(tables, function(table) {
    stopifnot(identical(table$EntrezID, tables[[1]]$EntrezID))
    lanes <- as.matrix(table[keep, grepl("^[A-D]_[1-4]_", names(table))])
    t(rowsum(t(lanes), sub("^(._.)_.*", "\\1", colnames(lanes))))
  })
  names <- unlist(lapply(counts, colnames))
  counts <- do.call(cbind, counts)
  site <- rep(sites, each = 16)
  dimnames(counts) <- list(tables[[1]]$EntrezID[keep], paste(site, names, sep = "_"))
  list(counts = counts, site = site, sample = substr(names, 1, 1),
    library = as.integer(substr(names, 3, 3)),
    symbol = as.character(tables[[1]]$Symbol[keep]))
}

# Per million, averaged over libraries.
seqc_mean <- function(data, site, sample, libraries = 1:4) {
  chosen <- data$site == site & data$sample == sample & data$library %in% libraries
  rowMeans(sweep(data$counts[, chosen], 2, colSums(data$counts[, chosen]), "/")) * 1e6
}

# log2 C/D from A and B alone. C is 3:1 and D is 1:3 by total RNA; `ratio` is how
# much more mRNA A contains, one number per site.
truth_seqc <- function(data) {
  per_site <- vapply(unique(data$site), function(site) {
    a <- seqc_mean(data, site, "A", 1:2)
    b <- seqc_mean(data, site, "B", 1:2)
    c_seen <- seqc_mean(data, site, "C")
    d_seen <- seqc_mean(data, site, "D")
    mix_c <- function(ratio) (3 * ratio * a + b) / (3 * ratio + 1)
    mix_d <- function(ratio) (ratio * a + 3 * b) / (ratio + 3)
    use <- pmin(a, b) > 1
    ratio <- stats::optimize(function(ratio)
      stats::median(abs(log2(mix_c(ratio) / c_seen)[use]) +
        abs(log2(mix_d(ratio) / d_seen)[use])), c(0.3, 4))$minimum
    log2((mix_c(ratio) + 1e-3) / (mix_d(ratio) + 1e-3))
  }, numeric(nrow(data$counts)))
  rowMeans(per_site)
}

check_truth <- function(data, truth) {
  seen <- rowMeans(vapply(unique(data$site), function(site)
    log2((seqc_mean(data, site, "C") + 1e-3) / (seqc_mean(data, site, "D") + 1e-3)),
    truth))
  use <- rowMeans(data$counts) >= 10 * mean(colSums(data$counts)) / 2e7
  taqman <- seqc_file("taqman.rda")
  detected <- rowSums(taqman[, grepl("^[AB][1-4]_detection", names(taqman))] == "P") == 8
  taqman <- taqman[detected & !duplicated(taqman$EntrezID), ]
  row <- match(taqman$EntrezID, rownames(data$counts))
  known <- !is.na(row) & use[row]
  ratio <- function(x, y) log2(rowMeans(x) / rowMeans(y))
  value <- function(sample) taqman[known, paste0(sample, 1:4, "_value")]
  sites <- unique(data$site)
  ab <- ratio(sapply(sites, function(s) seqc_mean(data, s, "A")) + 1e-3,
    sapply(sites, function(s) seqc_mean(data, s, "B")) + 1e-3)
  result <- c(mixtures = stats::cor(truth[use], seen[use]),
    taqman = stats::cor(ab[row[known]], ratio(value("A"), value("B"))))
  if (any(result < 0.9)) stop("The mixture truth failed its check: ",
    paste(names(result), round(result, 3), collapse = ", "))
  result
}

thin <- function(counts, depth) {
  p <- pmin(1, depth / colSums(counts))
  matrix(stats::rbinom(length(counts), counts, rep(p, each = nrow(counts))),
    nrow(counts), dimnames = dimnames(counts))
}

shares <- function(level, i) levels_of_overlap[[level]][(seq_len(3) + i - 2) %% 3 + 1]

expressed <- function(counts, batch)
  edgeR::filterByExpr(counts, group = batch) &
    colSums(rowsum(t(counts), batch) == 0) == 0

finish_draw <- function(counts, batch, group, truth, test, extra = NULL,
    symbol = NULL) {
  batch <- factor(batch)
  keep <- expressed(counts, batch)
  storage.mode(counts) <- "integer"
  list(counts = counts[keep, ], batch = batch, group = factor(group, c("2", "1")),
    truth = truth[keep], test = test, extra = extra[keep, ], symbol = symbol[keep])
}

# Group 1 is sample C and group 2 is sample D. `extra` holds the A and B
# libraries that only RUV-III may see.
draw_seqc <- function(data, truth, level, i) {
  share <- shares(level, i)
  sites <- unique(data$site)
  chosen <- unlist(lapply(1:3, function(k) {
    n <- 4 * share[k]
    pick <- function(sample, n)
      which(data$site == sites[k] & data$sample == sample)[sample.int(4, n)]
    c(pick("C", n), pick("D", 4 - n))
  }))
  extra <- which(data$sample %in% c("A", "B") & data$library %in% 3:4)
  finish_draw(thin(data$counts[, chosen], 2e7), data$site[chosen],
    ifelse(data$sample[chosen] == "C", "1", "2"), truth, "mixture",
    thin(data$counts[, extra], 2e7), data$symbol)
}

# Whole blood of healthy people from three studies, counted by NCBI with one
# pipeline. The study is the batch.
load_blood <- function() {
  healthy <- c(GSE72509 = "disease status: healthy", GSE107991 = "group: Control",
    GSE112057 = "disease state (diagnosis): Control")
  geo <- function(study, folder, file) download_cached(
    sprintf("https://ftp.ncbi.nlm.nih.gov/geo/%s/%snnn/%s", folder,
      sub("...$", "", study), file), file.path("validation/.cache/blood", basename(file)))
  counts <- lapply(names(healthy), function(study) {
    lines <- readLines(geo(study, "series",
      sprintf("%s/matrix/%s_series_matrix.txt.gz", study, study)))
    fields <- function(key) lapply(strsplit(grep(key, lines, value = TRUE), "\t"),
      function(x) gsub('"', "", x[-1]))
    chosen <- Reduce(`|`, lapply(fields("^!Sample_characteristics"), `==`,
      healthy[[study]]))
    table <- utils::read.delim(geo(study, "rnaseq_counts",
      paste0(study, "_raw_counts_GRCh38.p13_NCBI.tsv.gz")), row.names = 1)
    as.matrix(table[fields("^!Sample_geo_accession")[[1]][chosen]])
  })
  stopifnot(vapply(counts, ncol, 1L) == c(18, 12, 12),
    identical(rownames(counts[[1]]), rownames(counts[[2]])),
    identical(rownames(counts[[1]]), rownames(counts[[3]])))
  list(counts = do.call(cbind, counts),
    batch = rep(names(healthy), vapply(counts, ncol, 1L)))
}

load_controls <- function(role) {
  if (role == "second") return(load_blood())
  data <- if (role == "development") load_gfrn() else load_nasa()
  chosen <- data$group == if (role == "development") "gfp" else "GC"
  counts <- unname(data$counts[, chosen])
  dimnames(counts) <- list(paste0("g", seq_len(nrow(counts))),
    paste0("s", seq_len(ncol(counts))))
  list(counts = round(counts), batch = as.character(data$batch[chosen]))
}

draw_planted <- function(data, level, i, planted) {
  batches <- unique(data$batch)
  share <- shares(level, i)
  group <- rep("2", length(data$batch))
  for (k in 1:3) {
    members <- which(data$batch == batches[k])
    n <- length(members)
    first <- if (share[k] %in% 0:1) share[k] * n else
      min(max(round(share[k] * n), 1), n - 1)
    group[members[sample.int(n, first)]] <- "1"
  }
  counts <- data$counts
  truth <- numeric(nrow(counts))
  if (planted) {
    candidates <- which(expressed(counts, data$batch))
    genes <- sample(candidates, round(length(candidates) / 10))
    size <- stats::runif(length(genes), 0.5, 2)
    lowers_first <- seq_along(genes) %% 2 == 0
    truth[genes] <- ifelse(lowers_first, -size, size)
    target <- outer(lowers_first, group == "1", "==")
    counts[genes, ] <- stats::rbinom(length(target), counts[genes, ],
      ifelse(target, 2^-size, 1))
  }
  finish_draw(counts, data$batch, group, truth, if (planted) "planted" else "noise")
}
