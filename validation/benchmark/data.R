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

# Counts that NCBI made with one pipeline, for the samples of each study that have
# all the labels in `labels`. The study is the batch.
load_geo <- function(labels, folder, samples, most = Inf) {
  geo <- function(study, kind, file) download_cached(
    sprintf("https://ftp.ncbi.nlm.nih.gov/geo/%s/%snnn/%s", kind,
      sub("...$", "", study), file),
    file.path("validation/.cache", folder, basename(file)))
  counts <- lapply(names(labels), function(study) {
    lines <- readLines(geo(study, "series",
      sprintf("%s/matrix/%s_series_matrix.txt.gz", study, study)))
    fields <- function(key) lapply(strsplit(grep(key, lines, value = TRUE), "\t"),
      function(x) gsub('"', "", x[-1]))
    described <- fields("^!Sample_characteristics")
    chosen <- Reduce(`&`, lapply(labels[[study]], function(label)
      Reduce(`|`, lapply(described, `==`, label))))
    table <- utils::read.delim(geo(study, "rnaseq_counts",
      paste0(study, "_raw_counts_GRCh38.p13_NCBI.tsv.gz")), row.names = 1)
    names <- intersect(fields("^!Sample_geo_accession")[[1]][chosen], names(table))
    as.matrix(table[utils::head(names, most)])
  })
  stopifnot(vapply(counts, ncol, 1L) == samples,
    identical(rownames(counts[[1]]), rownames(counts[[2]])),
    identical(rownames(counts[[1]]), rownames(counts[[3]])))
  list(counts = do.call(cbind, counts), batch = rep(names(labels), samples))
}

# Whole blood of healthy people.
load_blood <- function() load_geo(list(GSE72509 = "disease status: healthy",
  GSE107991 = "group: Control", GSE112057 = "disease state (diagnosis): Control"),
  "blood", c(18, 12, 12))

# Resting thigh muscle of healthy men: the first 20 of each study.
load_muscle <- function() load_geo(list(GSE164471 = "gender: M",
  GSE175495 = c("tissue: Vastus lateralis skeletal muscle, dominant leg",
    "sample type: Untreated, rested healthy human sample"),
  GSE111016 = "sarcopenia status: no"), "muscle", c(20, 20, 20), 20)

# Skin of healthy people: the first 20 of each study.
load_skin <- function() load_geo(list(GSE121212 = "patient's condition: CTRL",
  GSE54456 = "tissue type: normal skin", GSE130955 = "diagnosis: healthy control"),
  "skin", c(20, 20, 20), 20)

# The ABRF study: reference RNA A and B from three kinds of libraries. The truth is
# log2 A/B by TaqMan, for the genes it detects in all eight runs.
load_abrf <- function() {
  table <- utils::read.table(download_cached(paste0("https://ftp.ncbi.nlm.nih.gov/",
    "geo/series/GSE48nnn/GSE48035/suppl/GSE48035_ILMN.counts.txt.gz"),
    "validation/.cache/abrf/GSE48035_ILMN.counts.txt.gz"), header = TRUE,
    check.names = FALSE)
  label <- regmatches(names(table),
    regexec("^ABRF-ILMN-(RNA|RIBO|L)-([AB])-[1-4]$", names(table)))
  chosen <- lengths(label) == 3
  symbol <- sub("^.*!", "", rownames(table))
  list(counts = as.matrix(table[chosen]), symbol = symbol,
    batch = vapply(label[chosen], `[`, "", 2),
    sample = vapply(label[chosen], `[`, "", 3))
}

truth_abrf <- function(data) {
  taqman <- seqc_file("taqman.rda")
  detected <- rowSums(taqman[, grepl("^[AB][1-4]_detection", names(taqman))] == "P") == 8
  taqman <- taqman[detected & !duplicated(taqman$Symbol), ]
  ratio <- log2(rowMeans(taqman[paste0("A", 1:4, "_value")]) /
    rowMeans(taqman[paste0("B", 1:4, "_value")]))
  truth <- unname(ratio[match(data$symbol, taqman$Symbol)])
  truth[duplicated(data$symbol)] <- NA
  seen <- vapply(unique(data$batch), function(batch) {
    mean <- function(sample) {
      counts <- data$counts[, data$batch == batch & data$sample == sample]
      rowMeans(sweep(counts, 2, colSums(counts), "/")) * 1e6
    }
    log2((mean("A") + 1e-3) / (mean("B") + 1e-3))
  }, truth)
  use <- !is.na(truth) & rowMeans(data$counts) >= 10
  found <- stats::cor(rowMeans(seen)[use], truth[use])
  message("truth check: taqman ", round(found, 3), ", ", sum(use), " genes")
  if (found < 0.9) stop("The TaqMan truth failed its check.")
  truth
}

# Group 1 is sample A and group 2 is sample B. One kind of library has only three
# of each, so its pure batches have three samples instead of four.
draw_abrf <- function(data, truth, level, i) {
  share <- shares(level, i)
  batches <- unique(data$batch)
  chosen <- unlist(lapply(1:3, function(k) {
    pick <- function(sample, n) {
      found <- which(data$batch == batches[k] & data$sample == sample)
      found[sample.int(length(found), min(n, length(found)))]
    }
    c(pick("A", 4 * share[k]), pick("B", 4 - 4 * share[k]))
  }))
  finish_draw(thin(data$counts[, chosen], 2e7), data$batch[chosen],
    ifelse(data$sample[chosen] == "A", "1", "2"), truth, "mixture")
}

load_controls <- function(role) {
  if (role == "second") return(load_blood())
  if (role == "third") return(load_muscle())
  if (role == "fourth") return(load_skin())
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
