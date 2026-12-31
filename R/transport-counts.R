midp_transport <- function(counts, observed_mu, reference_mu,
                           source_dispersion, target_dispersion) {
  valid_means <- is.finite(observed_mu) & observed_mu > 0 &
    is.finite(reference_mu) & reference_mu > 0
  if (!all(valid_means)) {
    abort_combatrefql("combatrefql_mapping_error",
      "Negative-binomial transport received invalid fitted means.",
      "*" = "Inspect the affected genes for numerical overflow or a non-estimable fit.",
      stage = "mapping", affected_genes = sum(rowSums(!valid_means) > 0))
  }
  if (any(!is.finite(source_dispersion)) || any(source_dispersion < 0) ||
      any(!is.finite(target_dispersion)) || any(target_dispersion < 0))
    abort_combatrefql("combatrefql_mapping_error",
      "Negative-binomial transport received invalid dispersions.",
      stage = "mapping")
  shape <- dim(counts)
  source_size <- array(ifelse(source_dispersion == 0, Inf, 1 / source_dispersion), shape)
  target_size <- array(ifelse(target_dispersion == 0, Inf, 1 / target_dispersion), shape)
  # Each count uses the tail it lies in, on the log scale: ordinary
  # probabilities cannot tell large counts apart. R's tail functions lose
  # accuracy somewhere below exp(-400), so counts further out than exp(-300) are
  # scaled like the quantile at that depth.
  deepest <- -300
  mapped <- probability <- array(0, shape)
  clipped <- 0L
  upper <- counts > observed_mu
  for (tail in list(!upper, upper)) {
    if (!any(tail)) next
    lower.tail <- identical(tail, !upper)
    y <- counts[tail]
    strict <- stats::pnbinom(if (lower.tail) y - 1 else y,
      mu = observed_mu[tail], size = source_size[tail],
      lower.tail = lower.tail, log.p = TRUE)
    half <- stats::dnbinom(y, mu = observed_mu[tail], size = source_size[tail],
      log = TRUE) + log(0.5)
    mass <- pmax(strict, half) + log1p(exp(-abs(strict - half)))
    far <- !is.finite(mass) | mass < deepest
    clipped <- clipped + sum(far)
    mass[far] <- deepest
    mapped[tail] <- stats::qnbinom(mass, mu = reference_mu[tail],
      size = target_size[tail], lower.tail = lower.tail, log.p = TRUE)
    if (any(far)) {
      i <- which(tail)[far]
      edge <- stats::qnbinom(mass[far], mu = observed_mu[i],
        size = source_size[i], lower.tail = lower.tail, log.p = TRUE)
      mapped[i] <- ifelse(edge > 0, round(counts[i] * mapped[i] / edge), counts[i])
    }
    probability[tail] <- if (lower.tail) exp(mass) else -expm1(mass)
  }
  storage.mode(mapped) <- "double"
  valid <- rowSums(is.na(mapped) | !is.finite(mapped) | mapped < 0 |
    abs(mapped - round(mapped)) > sqrt(.Machine$double.eps)) == 0
  list(counts = mapped, probability = probability, valid = valid,
    tail_events = clipped,
    zero_to_positive = sum(counts == 0 & mapped > 0, na.rm = TRUE),
    positive_to_zero = sum(counts > 0 & mapped == 0, na.rm = TRUE))
}

transport_counts <- function(counts, keep, batch, reference, fit,
                             contrasts, dispersion, chunk_size) {
  adjusted <- counts
  mapping <- list()
  supported_genes <- which(keep)
  mapping_valid <- rep(TRUE, length(supported_genes))
  failures <- list()
  for (source in setdiff(levels(batch), reference)) {
    started <- proc.time()[["elapsed"]]
    source_valid <- rep(TRUE, length(supported_genes))
    sample_idx <- which(batch == source)
    genes <- seq_along(supported_genes)
    posterior <- contrasts$posterior_delta[contrasts$source_batch == source]
    chunks <- split(genes, ceiling(seq_along(genes) / chunk_size))
    tail_events <- 0L
    zero_to_positive <- positive_to_zero <- 0L
    for (chunk in chunks) {
      observed_mu <- fit$fitted.values[chunk, sample_idx, drop = FALSE]
      delta <- posterior[chunk]
      reference_mu <- observed_mu * exp(-delta)
      source_phi <- dispersion$dispersion[chunk, sample_idx, drop = FALSE]
      target_phi <- matrix(dispersion$reference[chunk], length(chunk),
        length(sample_idx))
      target_genes <- supported_genes[chunk]
      valid_rows <- rowSums(!is.finite(observed_mu) | observed_mu <= 0 |
        !is.finite(reference_mu) | reference_mu <= 0) == 0
      if (any(!valid_rows)) {
        mapping_valid[chunk[!valid_rows]] <- FALSE
        source_valid[chunk[!valid_rows]] <- FALSE
        failures[[length(failures) + 1L]] <- data.frame(
          gene = rownames(counts)[target_genes[!valid_rows]], source_batch = source,
          class = "combatrefql_mapping_error",
          message = "Counterfactual prediction produced invalid fitted means.",
          stringsAsFactors = FALSE)
      }
      if (!any(valid_rows)) next
      mapped <- tryCatch(
        midp_transport(counts[target_genes[valid_rows], sample_idx, drop = FALSE],
          observed_mu[valid_rows, , drop = FALSE],
          reference_mu[valid_rows, , drop = FALSE],
          source_phi[valid_rows, , drop = FALSE],
          target_phi[valid_rows, , drop = FALSE]),
        combatrefql_mapping_error = function(error) error
      )
      if (inherits(mapped, "combatrefql_mapping_error")) {
        mapping_valid[chunk[valid_rows]] <- FALSE
        source_valid[chunk[valid_rows]] <- FALSE
        failures[[length(failures) + 1L]] <- data.frame(
          gene = rownames(counts)[target_genes[valid_rows]], source_batch = source,
          class = "combatrefql_mapping_error", message = conditionMessage(mapped),
          stringsAsFactors = FALSE)
      } else {
        valid_targets <- target_genes[valid_rows]
        if (any(!mapped$valid)) {
          failed_positions <- chunk[which(valid_rows)[!mapped$valid]]
          mapping_valid[failed_positions] <- FALSE
          source_valid[failed_positions] <- FALSE
          failures[[length(failures) + 1L]] <- data.frame(
            gene = rownames(counts)[valid_targets[!mapped$valid]],
            source_batch = source, class = "combatrefql_mapping_error",
            message = "NB transport produced invalid adjusted counts.",
            stringsAsFactors = FALSE)
        }
        adjusted[valid_targets[mapped$valid], sample_idx] <-
          mapped$counts[mapped$valid, , drop = FALSE]
        tail_events <- tail_events + mapped$tail_events
        zero_to_positive <- zero_to_positive + mapped$zero_to_positive
        positive_to_zero <- positive_to_zero + mapped$positive_to_zero
      }
    }
    mapping[[source]] <- data.frame(
      source_batch = source, reference_batch = reference,
      genes_attempted = sum(keep),
      genes_adjusted = sum(source_valid), genes_failed = sum(!source_valid),
      source_dispersion_min = min(dispersion$dispersion[, sample_idx]),
      source_dispersion_max = max(dispersion$dispersion[, sample_idx]),
      target_dispersion_min = min(dispersion$reference),
      target_dispersion_max = max(dispersion$reference),
      zero_to_positive = zero_to_positive,
      positive_to_zero = positive_to_zero, tail_events = tail_events,
      reference_invariant = identical(adjusted[, batch == reference, drop = FALSE],
        counts[, batch == reference, drop = FALSE]),
      seconds = proc.time()[["elapsed"]] - started, stringsAsFactors = FALSE)
  }
  failed_genes <- supported_genes[!mapping_valid]
  if (length(failed_genes)) adjusted[failed_genes, ] <- counts[failed_genes, ]
  if (!identical(adjusted[, batch == reference, drop = FALSE],
      counts[, batch == reference, drop = FALSE]))
    abort_combatrefql("combatrefql_internal_error",
      "Reference-batch counts changed during transport.", stage = "mapping")
  list(counts = adjusted, mapping = do.call(rbind, mapping),
       mapping_valid = mapping_valid,
       failures = if (length(failures)) do.call(rbind, failures) else
         data.frame(gene = character(), source_batch = character(),
           class = character(), message = character()))
}
