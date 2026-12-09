#!/usr/bin/env Rscript

# QC exploratorio de methylation_fraction en archivos DNMTools.
# Solo R base. Compatible con R 4.0.4.
# Ejecutar source() desde la raiz del repositorio.

# Reutiliza el lector/validador por bloques y las definiciones de cobertura,
# acumulacion dispersa, porcentajes y escritura TSV ya validadas.
source("scripts/explore_cpgx.R")

methylation_contexts <- c("CpG", "CpGx", "both")

methylation_bin_labels <- c(
  "exact_0",
  vapply(0:99, function(i) paste0(
    if (i == 0L) "(" else "[",
    sprintf("%.2f", i / 100), ",", sprintf("%.2f", (i + 1L) / 100), ")"
  ), character(1)),
  "exact_1"
)

new_methylation_stat <- function() {
  list(
    n_records = 0,
    n_zero_coverage = 0,
    n_positive_coverage = 0,
    total_coverage = 0,
    sum_methylation = 0,
    weighted_sum_methylation = 0,
    n_exact_0 = 0,
    n_intermediate = 0,
    n_exact_1 = 0,
    methylation_histogram = setNames(numeric(length(methylation_bin_labels)),
                                     methylation_bin_labels)
  )
}

update_methylation_stat <- function(stat, datos) {
  stat$n_records <- stat$n_records + nrow(datos)
  zero <- datos$coverage == 0
  positive <- !zero
  stat$n_zero_coverage <- stat$n_zero_coverage + sum(zero)
  stat$n_positive_coverage <- stat$n_positive_coverage + sum(positive)
  stat$total_coverage <- stat$total_coverage + sum(datos$coverage)
  if (!any(positive)) return(stat)

  fraction <- datos$methylation_fraction[positive]
  coverage <- datos$coverage[positive]
  stat$sum_methylation <- stat$sum_methylation + sum(fraction)
  stat$weighted_sum_methylation <- stat$weighted_sum_methylation +
    sum(fraction * coverage)
  stat$n_exact_0 <- stat$n_exact_0 + sum(fraction == 0)
  stat$n_exact_1 <- stat$n_exact_1 + sum(fraction == 1)
  stat$n_intermediate <- stat$n_intermediate + sum(fraction > 0 & fraction < 1)

  bins <- integer(length(fraction))
  bins[fraction == 0] <- 1L
  bins[fraction == 1] <- length(methylation_bin_labels)
  middle <- fraction > 0 & fraction < 1
  bins[middle] <- 2L + floor(fraction[middle] * 100)
  counts <- table(factor(bins, levels = seq_along(methylation_bin_labels)))
  stat$methylation_histogram <- stat$methylation_histogram + as.numeric(counts)
  stat
}

# Referencia independiente: procesa cada registro del bloque con una logica
# deliberadamente distinta de la actualizacion vectorizada principal. No
# conserva registros fuera del bloque actual.
update_reference_stat <- function(stat, datos) {
  stat$n_records <- stat$n_records + nrow(datos)
  for (j in seq_len(nrow(datos))) {
    coverage <- datos$coverage[[j]]
    if (coverage == 0) {
      stat$n_zero_coverage <- stat$n_zero_coverage + 1
      next
    }
    fraction <- datos$methylation_fraction[[j]]
    stat$n_positive_coverage <- stat$n_positive_coverage + 1
    stat$total_coverage <- stat$total_coverage + coverage
    stat$sum_methylation <- stat$sum_methylation + fraction
    stat$weighted_sum_methylation <- stat$weighted_sum_methylation + fraction * coverage
    if (fraction == 0) {
      stat$n_exact_0 <- stat$n_exact_0 + 1
      index <- 1L
    } else if (fraction == 1) {
      stat$n_exact_1 <- stat$n_exact_1 + 1
      index <- length(methylation_bin_labels)
    } else {
      stat$n_intermediate <- stat$n_intermediate + 1
      index <- 2L + floor(fraction * 100)
    }
    stat$methylation_histogram[[index]] <-
      stat$methylation_histogram[[index]] + 1
  }
  stat
}

new_methylation_stat_set <- function() {
  result <- setNames(lapply(methylation_contexts, function(x) new_methylation_stat()),
                     methylation_contexts)
  for (context in methylation_contexts)
    for (bin in coverage_bins)
      result[[context]][[bin]] <- new_methylation_stat()
  result
}

stat_mean_locus <- function(stat) {
  if (stat$n_positive_coverage == 0) NA_real_ else
    stat$sum_methylation / stat$n_positive_coverage
}

stat_mean_weighted <- function(stat) {
  if (stat$total_coverage == 0) NA_real_ else
    stat$weighted_sum_methylation / stat$total_coverage
}

independent_percent <- function(num, den) {
  n_num <- length(num); n_den <- length(den)
  if (n_num == 0L || n_den == 0L) {
    if (n_num == n_den) return(numeric())
    stop("Longitudes incompatibles en porcentaje independiente.", call. = FALSE)
  }
  if (!(n_num == n_den || n_num == 1L || n_den == 1L))
    stop("Longitudes incompatibles en porcentaje independiente.", call. = FALSE)
  n <- max(n_num, n_den)
  num <- rep(num, length.out = n); den <- rep(den, length.out = n)
  out <- rep(NA_real_, n)
  valid <- !is.na(num) & !is.na(den) & den != 0
  out[valid] <- 100 * num[valid] / den[valid]
  out
}

summary_row_methylation <- function(stat, sample, context, coverage_bin = NA_character_) {
  n_positive <- stat$n_positive_coverage
  data.frame(
    sample = sample, context = context, coverage_bin = coverage_bin,
    n_records = stat$n_records,
    n_zero_coverage = stat$n_zero_coverage,
    pct_zero_coverage = percent_or_na(stat$n_zero_coverage, stat$n_records),
    n_positive_coverage = n_positive,
    total_coverage = stat$total_coverage,
    mean_methylation_locus = stat_mean_locus(stat),
    mean_methylation_coverage_weighted = stat_mean_weighted(stat),
    n_exact_0 = stat$n_exact_0,
    pct_exact_0 = percent_or_na(stat$n_exact_0, n_positive),
    n_intermediate = stat$n_intermediate,
    pct_intermediate = percent_or_na(stat$n_intermediate, n_positive),
    n_exact_1 = stat$n_exact_1,
    pct_exact_1 = percent_or_na(stat$n_exact_1, n_positive),
    stringsAsFactors = FALSE
  )
}

make_methylation_distribution <- function(stats, samples, contexts = methylation_contexts) {
  rows <- list(); k <- 0L
  for (i in seq_along(samples)) for (context in contexts) {
    hist <- stats[[i]][[context]]$methylation_histogram
    for (j in seq_along(hist)) {
      k <- k + 1L
      rows[[k]] <- data.frame(
        sample = samples[[i]], context = context,
        methylation_bin = names(hist)[[j]], n_loci = unname(hist[[j]]),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

make_methylation_by_coverage <- function(stats, samples) {
  rows <- list(); k <- 0L
  for (i in seq_along(samples)) for (context in methylation_contexts) {
    for (bin in coverage_bins) {
      k <- k + 1L
      rows[[k]] <- summary_row_methylation(
        stats[[i]][[context]][[bin]], samples[[i]], context, bin
      )
    }
  }
  do.call(rbind, rows)
}

make_methylation_distribution_by_coverage <- function(stats, samples) {
  rows <- list(); k <- 0L
  for (i in seq_along(samples)) for (context in methylation_contexts) {
    for (coverage_bin in coverage_bins) {
      hist <- stats[[i]][[context]][[coverage_bin]]$methylation_histogram
      for (j in seq_along(hist)) {
        k <- k + 1L
        rows[[k]] <- data.frame(
          sample = samples[[i]], context = context,
          coverage_bin = coverage_bin, methylation_bin = names(hist)[[j]],
          n_loci = unname(hist[[j]]), stringsAsFactors = FALSE
        )
      }
    }
  }
  do.call(rbind, rows)
}

numeric_equal <- function(actual, expected, tolerance = 1e-10) {
  if (length(actual) != length(expected)) return(FALSE)
  same_na <- is.na(actual) == is.na(expected)
  all(same_na & (is.na(actual) | abs(actual - expected) <= tolerance))
}

check_stat_row <- function(row, reference, tolerance = 1e-10) {
  if (nrow(row) != 1L) return(FALSE)
  count_columns <- c("n_records", "n_zero_coverage", "n_positive_coverage",
                     "total_coverage", "n_exact_0", "n_intermediate", "n_exact_1")
  counts_ok <- all(vapply(count_columns, function(column)
    identical(as.numeric(row[[column]]), as.numeric(reference[[column]])), logical(1)))
  expected_means <- c(
    if (reference$n_positive_coverage == 0) NA_real_ else
      reference$sum_methylation / reference$n_positive_coverage,
    if (reference$total_coverage == 0) NA_real_ else
      reference$weighted_sum_methylation / reference$total_coverage
  )
  means_ok <- numeric_equal(
    c(row$mean_methylation_locus, row$mean_methylation_coverage_weighted),
    expected_means, tolerance
  )
  expected_percentages <- c(
    independent_percent(reference$n_zero_coverage, reference$n_records),
    independent_percent(reference$n_exact_0, reference$n_positive_coverage),
    independent_percent(reference$n_intermediate, reference$n_positive_coverage),
    independent_percent(reference$n_exact_1, reference$n_positive_coverage)
  )
  observed_percentages <- c(row$pct_zero_coverage, row$pct_exact_0,
                            row$pct_intermediate, row$pct_exact_1)
  percentages_ok <- numeric_equal(observed_percentages, expected_percentages, tolerance)
  partition_ok <- reference$n_records ==
    reference$n_zero_coverage + reference$n_positive_coverage &&
    reference$n_positive_coverage == reference$n_exact_0 +
      reference$n_intermediate + reference$n_exact_1
  empty_group_ok <- if (reference$n_positive_coverage == 0) {
    is.na(row$mean_methylation_locus) &&
      is.na(row$mean_methylation_coverage_weighted) &&
      all(is.na(observed_percentages[c(2L, 3L, 4L)]))
  } else TRUE
  counts_ok && means_ok && percentages_ok && partition_ok && empty_group_ok
}

check_methylation_invariants <- function(reference, summary, by_coverage,
                                         distribution, distribution_by_coverage,
                                         structural) {
  rows <- list(); k <- 0L
  expected_bins <- methylation_bin_labels
  for (i in seq_along(reference)) for (context in methylation_contexts) {
    stat <- reference[[i]][[context]]
    sample <- names(reference)[[i]]
    row <- summary[summary$sample == sample &
                     summary$context == context, , drop = FALSE]
    if (nrow(row) != 1L) stop("Resumen incompleto en invariantes.", call. = FALSE)
    dist <- distribution[distribution$sample == sample &
                           distribution$context == context, , drop = FALSE]
    hist_ok <- nrow(dist) == length(expected_bins) &&
      identical(as.character(dist$methylation_bin), expected_bins) &&
      numeric_equal(dist$n_loci, stat$methylation_histogram) &&
      sum(dist$n_loci) == stat$n_positive_coverage
    summary_ok <- check_stat_row(row, stat)
    cov <- by_coverage[by_coverage$sample == sample &
                         by_coverage$context == context, , drop = FALSE]
    cov_dist <- distribution_by_coverage[
      distribution_by_coverage$sample == sample &
        distribution_by_coverage$context == context, , drop = FALSE]
    coverage_rows_ok <- nrow(cov) == length(coverage_bins) &&
      all(vapply(coverage_bins, function(bin) {
        expected <- reference[[i]][[context]][[bin]]
        observed <- cov[cov$coverage_bin == bin, , drop = FALSE]
        observed_dist <- cov_dist[cov_dist$coverage_bin == bin, , drop = FALSE]
        nrow(observed_dist) == length(expected_bins) &&
          identical(as.character(observed_dist$methylation_bin), expected_bins) &&
          check_stat_row(observed, expected) &&
          numeric_equal(observed_dist$n_loci, expected$methylation_histogram)
      }, logical(1)))
    partition_ok <- sum(cov$n_records) == stat$n_records &&
      sum(cov$n_zero_coverage) == stat$n_zero_coverage &&
      sum(cov$n_positive_coverage) == stat$n_positive_coverage &&
      sum(cov_dist$n_loci) == stat$n_positive_coverage
    k <- k + 1L
    rows[[k]] <- data.frame(
      sample = sample, context = context,
      invariant = c("summary_reference", "histogram_reference",
                    "coverage_rows_reference", "coverage_partition"),
      passed = c(summary_ok, hist_ok, coverage_rows_ok, partition_ok),
      stringsAsFactors = FALSE
    )
  }
  result <- do.call(rbind, rows)
  coherence_rows <- list(); c <- 0L
  for (sample in names(reference)) {
    sample_summary <- summary[summary$sample == sample, , drop = FALSE]
    get_row <- function(context) sample_summary[sample_summary$context == context, , drop = FALSE]
    cpg <- get_row("CpG"); cpgx <- get_row("CpGx"); both <- get_row("both")
    count_columns <- c("n_records", "n_zero_coverage", "n_positive_coverage",
                       "total_coverage", "n_exact_0", "n_intermediate", "n_exact_1")
    counts_coherent <- all(vapply(count_columns, function(column)
      both[[column]] == cpg[[column]] + cpgx[[column]], logical(1)))
    sample_distribution <- distribution[distribution$sample == sample, , drop = FALSE]
    get_hist <- function(context) sample_distribution[
      sample_distribution$context == context, , drop = FALSE]
    d_cpg <- get_hist("CpG"); d_cpgx <- get_hist("CpGx"); d_both <- get_hist("both")
    hist_coherent <- identical(d_both$methylation_bin, d_cpg$methylation_bin) &&
      identical(d_both$n_loci, d_cpg$n_loci + d_cpgx$n_loci)
    reference_coherent <- all(vapply(count_columns, function(column)
      reference[[sample]][["both"]][[column]] ==
        reference[[sample]][["CpG"]][[column]] +
        reference[[sample]][["CpGx"]][[column]], logical(1)))
    c <- c + 1L
    coherence_rows[[c]] <- data.frame(
      sample = sample, context = "both",
      invariant = "both_equals_CpG_plus_CpGx",
      passed = counts_coherent && hist_coherent && reference_coherent,
      stringsAsFactors = FALSE
    )
  }
  structural_rows <- lapply(seq_len(nrow(structural)), function(i) data.frame(
    sample = structural$sample[[i]], context = "structural",
    invariant = c("records_read", "positions_ordered", "positions_in_bounds",
                  "positive_strand_required_for_symmetrized_input"),
    passed = c(structural$n_records[[i]] > 0,
               structural$positions_ordered[[i]],
               structural$positions_in_bounds[[i]],
               structural$all_positive_strand[[i]]),
    stringsAsFactors = FALSE
  ))
  result <- rbind(result, do.call(rbind, coherence_rows))
  result <- rbind(result, do.call(rbind, structural_rows))
  if (!all(result$passed)) stop("Falló una invariante de metilación.", call. = FALSE)
  result
}

qc_methylation <- function(input_dir, output_dir, block_size = 100000L) {
  if (!dir.exists(input_dir)) stop("La carpeta de entrada no existe.", call. = FALSE)
  if (dir.exists(output_dir)) stop("La salida ya existe; use una carpeta nueva.", call. = FALSE)
  if (!dir.exists(dirname(output_dir))) stop("La carpeta padre de salida no existe.", call. = FALSE)
  if (!is.numeric(block_size) || length(block_size) != 1L || !is.finite(block_size) ||
      block_size < 1 || block_size != floor(block_size) || block_size > .Machine$integer.max)
    stop("block_size debe ser un entero positivo.", call. = FALSE)

  files <- sort(list.files(input_dir, pattern = "_sym_CpG\\.meth\\.gz$",
                           full.names = TRUE, recursive = FALSE))
  if (!length(files)) stop("No hay archivos *_sym_CpG.meth.gz.", call. = FALSE)
  samples <- sub("_sym_CpG\\.meth\\.gz$", "", basename(files))
  if (anyDuplicated(samples)) stop("Identificadores de muestra repetidos.", call. = FALSE)

  stats <- lapply(seq_along(files), function(i) new_methylation_stat_set())
  names(stats) <- samples
  reference <- lapply(seq_along(files), function(i) new_methylation_stat_set())
  names(reference) <- samples

  unexpected <- vector("list", length(files)); names(unexpected) <- samples
  states <- lapply(files, abrir_validador_dnmtools, as.integer(block_size))
  on.exit(lapply(states, cerrar_validador_dnmtools), add = TRUE)
  for (i in seq_along(states)) {
    repeat {
      datos <- leer_bloque_validador_dnmtools(states[[i]])
      if (is.null(datos)) break
      actualizar_estado_dnmtools(states[[i]], datos)
      recognized <- datos$context %in% c("CpG", "CpGx")
      if (any(!recognized)) {
        tab <- named_table(datos$context[!recognized])
        unexpected[[i]] <- add_counts(unexpected[[i]], tab)
      }
      for (context in c("CpG", "CpGx")) {
        current <- datos$context == context
        if (!any(current)) next
        subset <- datos[current, , drop = FALSE]
        stats[[i]][[context]] <- update_methylation_stat(stats[[i]][[context]], subset)
        stats[[i]][["both"]] <- update_methylation_stat(stats[[i]][["both"]], subset)
        reference[[i]][[context]] <- update_reference_stat(reference[[i]][[context]], subset)
        reference[[i]][["both"]] <- update_reference_stat(reference[[i]][["both"]], subset)
        labels <- as.character(coverage_labels(subset$coverage))
        for (bin in coverage_bins) {
          in_bin <- labels == bin
          if (any(in_bin)) {
            chunk <- subset[in_bin, , drop = FALSE]
            stats[[i]][[context]][[bin]] <-
              update_methylation_stat(stats[[i]][[context]][[bin]], chunk)
            stats[[i]][["both"]][[bin]] <-
              update_methylation_stat(stats[[i]][["both"]][[bin]], chunk)
            reference[[i]][[context]][[bin]] <-
              update_reference_stat(reference[[i]][[context]][[bin]], chunk)
            reference[[i]][["both"]][[bin]] <-
              update_reference_stat(reference[[i]][["both"]][[bin]], chunk)
          }
        }
      }
    }
    if (states[[i]]$n_records == 0L)
      stop("El archivo no contiene registros: ", files[[i]], call. = FALSE)
    if (!isTRUE(states[[i]]$ordenado))
      stop("Error estructural en archivo simetrizado (orden): ", files[[i]], call. = FALSE)
    if (!isTRUE(states[[i]]$en_rango))
      stop("Error estructural en archivo simetrizado (coordenadas fuera de rango): ",
           files[[i]], call. = FALSE)
    if (!isTRUE(states[[i]]$hebra_positiva))
      stop("Contrato de entrada simetrizada incumplido (se requiere hebra positiva): ",
           files[[i]], call. = FALSE)
  }

  structural <- data.frame(
    sample = samples,
    n_records = vapply(states, function(x) x$n_records, numeric(1)),
    positions_ordered = vapply(states, function(x) x$ordenado, logical(1)),
    positions_in_bounds = vapply(states, function(x) x$en_rango, logical(1)),
    all_positive_strand = vapply(states, function(x) x$hebra_positiva, logical(1)),
    stringsAsFactors = FALSE
  )

  summary <- do.call(rbind, lapply(seq_along(stats), function(i) {
    do.call(rbind, lapply(methylation_contexts, function(context)
      summary_row_methylation(stats[[i]][[context]], samples[[i]], context)))
  }))
  by_coverage <- make_methylation_by_coverage(stats, samples)
  distribution <- make_methylation_distribution(stats, samples)
  distribution_by_coverage <- make_methylation_distribution_by_coverage(stats, samples)
  unexpected_table <- do.call(rbind, lapply(seq_along(unexpected), function(i) {
    values <- unexpected[[i]]
    if (!length(values)) return(data.frame(sample = character(), context = character(),
                                           n_records = numeric(), stringsAsFactors = FALSE))
    data.frame(sample = samples[[i]], context = names(values),
               n_records = as.numeric(values), stringsAsFactors = FALSE)
  }))
  # El total de registros inesperados no se incluye en CpG + CpGx.
  if (!nrow(unexpected_table)) unexpected_table <-
    data.frame(sample = character(), context = character(), n_records = numeric(),
               stringsAsFactors = FALSE)

  invariants <- check_methylation_invariants(reference, summary, by_coverage,
                                             distribution, distribution_by_coverage,
                                             structural)
  meta <- data.frame(
    key = c("analysis", "R_version", "block_size", "n_samples", "input_pattern",
            "contexts", "methylation_bin_width", "methylation_bin_definition",
            "coverage_bins", "zero_coverage_policy", "weighted_mean_note"),
    value = c("qc_methylation", paste(R.version$major, R.version$minor, sep = "."),
              block_size, length(files), "*_sym_CpG.meth.gz", "CpG;CpGx;both", "0.01",
              "exact_0;100 fixed-width open bins;exact_1",
              paste(coverage_bins, collapse = ";"),
              "Excluded from all methylation statistics; counted separately.",
              "Approximation when input fractions are rounded."),
    stringsAsFactors = FALSE
  )

  tmp <- tempfile(paste0(".", basename(output_dir), ".tmp-"), dirname(output_dir))
  dir.create(tmp)
  ok <- FALSE
  on.exit(if (dir.exists(tmp) && !ok) unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)
  write_tsv(summary, file.path(tmp, "sample_methylation_summary.tsv"))
  write_tsv(distribution, file.path(tmp, "methylation_distribution.tsv"))
  write_tsv(by_coverage, file.path(tmp, "methylation_by_coverage.tsv"))
  write_tsv(distribution_by_coverage,
            file.path(tmp, "methylation_distribution_by_coverage.tsv"))
  write_tsv(unexpected_table, file.path(tmp, "unexpected_contexts.tsv"))
  write_tsv(meta, file.path(tmp, "run_metadata.tsv"))
  write_tsv(invariants, file.path(tmp, "invariants.tsv"))
  if (dir.exists(output_dir) || !file.rename(tmp, output_dir))
    stop("No se pudo publicar la carpeta de resultados.", call. = FALSE)
  ok <- TRUE
  message("QC exploratorio de metilación completado: ", output_dir)
  invisible(output_dir)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 2L || length(args) > 3L)
    stop("Uso: Rscript --vanilla scripts/qc_methylation.R entrada salida [registros_por_bloque]",
         call. = FALSE)
  qc_methylation(args[[1L]], args[[2L]],
                 if (length(args) == 3L) suppressWarnings(as.numeric(args[[3L]])) else 100000L)
}
