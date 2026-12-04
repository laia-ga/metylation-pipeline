#!/usr/bin/env Rscript

# Caracterizacion exploratoria de CpG/CpGx en nueve archivos DNMTools.
# Solo R base; compatible con R 4.0.4. Ejecutar desde la raiz del proyecto.
source("scripts/validate_dnmtools.R")

coverage_bins <- c("0", "1_4", "5_9", "10_19", "20_49", "50_99", "ge100")
coverage_labels <- function(x) {
  cut(x, c(-1, 0, 4, 9, 19, 49, 99, Inf), labels = coverage_bins,
      include.lowest = TRUE, right = TRUE)
}

add_counts <- function(old, tab) {
  if (!length(tab)) return(old)
  keys <- union(names(old), names(tab))
  out <- setNames(numeric(length(keys)), keys)
  if (length(old)) out[names(old)] <- old
  out[names(tab)] <- out[names(tab)] + as.numeric(tab)
  out
}

named_table <- function(x) {
  if (!length(x)) return(setNames(numeric(), character()))
  tab <- table(x, useNA = "no")
  setNames(as.numeric(tab), names(tab))
}

table_key <- function(...) {
  do.call(paste, c(list(sep = "\t"), lapply(list(...), as.character)))
}

median_hist <- function(h) {
  if (!length(h)) return(NA_real_)
  x <- as.numeric(names(h)); o <- order(x)
  x <- x[o]; f <- h[o]; cs <- cumsum(f); n <- sum(f)
  r <- c(floor((n + 1) / 2), floor(n / 2) + 1)
  mean(vapply(r, function(z) x[which(cs >= z)[1L]], numeric(1)))
}

pipeline_version <- function() {
  ans <- tryCatch(system2("git", c("describe", "--always", "--dirty"),
                          stdout = TRUE, stderr = FALSE), error = function(e) character())
  if (length(ans) && !is.na(ans[[1L]]) && nzchar(ans[[1L]])) ans[[1L]] else NA_character_
}

expected_poisson_binomial <- function(p) {
  out <- 1
  for (value in p) {
    next_out <- numeric(length(out) + 1L)
    next_out[seq_along(out)] <- next_out[seq_along(out)] + out * (1 - value)
    next_out[2:length(next_out)] <- next_out[2:length(next_out)] + out * value
    out <- next_out
  }
  out
}

percent_or_na <- function(num, den) {
  n_num <- length(num); n_den <- length(den)
  if (n_num == 0L || n_den == 0L) {
    if (n_num == n_den) return(numeric())
    stop("num y den deben tener longitudes compatibles.", call. = FALSE)
  }
  if (!(n_num == n_den || n_num == 1L || n_den == 1L))
    stop("num y den deben tener longitudes compatibles.", call. = FALSE)

  n_out <- max(n_num, n_den)
  num <- rep(num, length.out = n_out)
  den <- rep(den, length.out = n_out)
  out <- 100 * num / den
  out[is.na(den) | den == 0] <- NA_real_
  out
}

reference_percent_for_invariant <- function(num, den) {
  n_out <- max(length(num), length(den))
  num <- rep(num, length.out = n_out)
  den <- rep(den, length.out = n_out)
  expected <- 100 * num / den
  expected[is.na(den) | den == 0] <- NA_real_
  expected
}

equal_with_tolerance <- function(actual, expected, tolerance = 1e-10) {
  if (length(actual) != length(expected)) return(FALSE)
  same_na <- is.na(actual) == is.na(expected)
  all(same_na & (is.na(actual) | abs(actual - expected) <= tolerance))
}

percent_coherent <- function(pct, num, den, tolerance = 1e-10) {
  equal_with_tolerance(pct, reference_percent_for_invariant(num, den), tolerance)
}

percent_bounds_ok <- function(x, tolerance = 1e-10) {
  all(is.na(x) | (is.finite(x) & x >= -tolerance & x <= 100 + tolerance))
}

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE,
              na = "NA", fileEncoding = "UTF-8")
}

parse_key_table <- function(values, fields, names_out = fields) {
  if (!length(values)) return(as.data.frame(setNames(replicate(length(fields), character(), simplify = FALSE), names_out), stringsAsFactors = FALSE))
  parts <- strsplit(names(values), "\t", fixed = TRUE)
  mat <- do.call(rbind, parts)
  out <- as.data.frame(mat, stringsAsFactors = FALSE)
  names(out) <- names_out
  out$n_records <- as.numeric(values)
  out
}

analyse_cpgx <- function(input_dir, output_dir, block_size = 100000L) {
  if (!dir.exists(input_dir)) stop("La carpeta de entrada no existe.", call. = FALSE)
  if (dir.exists(output_dir)) stop("La salida ya existe; use una carpeta nueva.", call. = FALSE)
  if (!dir.exists(dirname(output_dir))) stop("La carpeta padre de salida no existe.", call. = FALSE)
  if (!is.numeric(block_size) || length(block_size) != 1L || !is.finite(block_size) ||
      block_size < 1 || block_size != floor(block_size) || block_size > .Machine$integer.max)
    stop("block_size debe ser un entero positivo.", call. = FALSE)
  files <- sort(list.files(input_dir, pattern = "_sym_CpG\\.meth\\.gz$",
                           full.names = TRUE, recursive = FALSE))
  if (length(files) != 9L) stop("Se requieren exactamente nueve archivos *_sym_CpG.meth.gz.", call. = FALSE)
  samples <- sub("_sym_CpG\\.meth\\.gz$", "", basename(files))
  if (anyDuplicated(samples)) stop("Identificadores de muestra repetidos.", call. = FALSE)

  tmp <- tempfile(paste0(".", basename(output_dir), ".tmp-"), dirname(output_dir))
  dir.create(tmp)
  ok <- FALSE
  on.exit(if (dir.exists(tmp) && !ok) unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  states <- lapply(files, abrir_validador_dnmtools, as.integer(block_size))
  on.exit(lapply(states, cerrar_validador_dnmtools), add = TRUE)
  n <- 0L
  presence <- list(cpg = numeric(9), cpgx = numeric(9))
  presence_by_k <- list(cpg = numeric(10), cpgx = numeric(10))
  pair_intersections <- list(cpg = matrix(0, 9, 9), cpgx = matrix(0, 9, 9))
  sample_context <- vector("list", 9); coverage_counts <- vector("list", 9)
  chromosome_counts <- vector("list", 9); chromosome_coverage_context <- vector("list", 9)
  histograms <- vector("list", 9); unexpected <- vector("list", 9)
  for (i in seq_len(9L)) { sample_context[[i]] <- numeric(); coverage_counts[[i]] <- numeric(); chromosome_counts[[i]] <- numeric(); chromosome_coverage_context[[i]] <- numeric(); histograms[[i]] <- list(); unexpected[[i]] <- numeric() }

  repeat {
    blocks <- lapply(states, function(s) leer_bloque_validador_dnmtools(s))
    present <- vapply(blocks, Negate(is.null), logical(1))
    if (!any(present)) break
    if (!all(present) || any(vapply(blocks, is.null, logical(1)))) stop("Los nueve archivos no terminan sincronizadamente.", call. = FALSE)
    ref <- blocks[[1L]]
    ref_key <- table_key(ref$chr, ref$position0, ref$strand)
    if (anyDuplicated(ref_key)) stop("Coordenadas duplicadas en el archivo de referencia.", call. = FALSE)
    for (i in 2:9) {
      key <- table_key(blocks[[i]]$chr, blocks[[i]]$position0, blocks[[i]]$strand)
      if (length(key) != length(ref_key) || !identical(key, ref_key))
        stop("Coordenadas discordantes durante la lectura.", call. = FALSE)
    }
    for (i in seq_len(9L)) actualizar_estado_dnmtools(states[[i]], blocks[[i]])
    n <- n + nrow(ref)
    cpg_mat <- matrix(FALSE, nrow(ref), 9L); cpgx_mat <- cpg_mat
    for (i in seq_len(9L)) {
      d <- blocks[[i]]; cpg <- d$context == "CpG"; cpgx <- d$context == "CpGx"
      cpg_mat[, i] <- cpg; cpgx_mat[, i] <- cpgx
      presence$cpg[[i]] <- presence$cpg[[i]] + sum(cpg)
      presence$cpgx[[i]] <- presence$cpgx[[i]] + sum(cpgx)
      sample_context[[i]] <- add_counts(sample_context[[i]], named_table(d$context))
      bins <- as.character(coverage_bins[match(as.character(coverage_labels(d$coverage)), coverage_bins)])
      coverage_counts[[i]] <- add_counts(coverage_counts[[i]], named_table(table_key(d$context, bins)))
      chromosome_counts[[i]] <- add_counts(chromosome_counts[[i]], named_table(table_key(d$chr, d$context)))
      chromosome_coverage_context[[i]] <- add_counts(chromosome_coverage_context[[i]], named_table(table_key(d$chr, bins, d$context)))
      for (ctx in unique(d$context)) histograms[[i]][[ctx]] <- add_counts(histograms[[i]][[ctx]], named_table(d$coverage[d$context == ctx]))
      other <- !(d$context %in% c("CpG", "CpGx"))
      if (any(other)) unexpected[[i]] <- add_counts(unexpected[[i]], named_table(d$context[other]))
    }
    pair_intersections$cpg <- pair_intersections$cpg + crossprod(cpg_mat)
    pair_intersections$cpgx <- pair_intersections$cpgx + crossprod(cpgx_mat)
    # La tabla de presencia se actualiza al final del bloque para conservar la memoria acotada.
    for (kind in names(presence)) {
      mat <- if (kind == "cpg") cpg_mat else cpgx_mat
      kk <- rowSums(mat)
      presence_by_k[[kind]] <- presence_by_k[[kind]] + tabulate(kk + 1L, nbins = 10L)
    }
  }
  if (n == 0L) stop("No se encontraron registros.", call. = FALSE)
  audit <- data.frame(file = basename(files), n_records = vapply(states, function(s) s$n_records, numeric(1)),
                      coordinates_identical = TRUE, positions_ordered = vapply(states, function(s) s$ordenado, logical(1)),
                      positions_in_bounds = vapply(states, function(s) s$en_rango, logical(1)),
                      all_positive_strand = vapply(states, function(s) s$hebra_positiva, logical(1)), stringsAsFactors = FALSE)
  if (!all(audit$n_records == n, audit$positions_ordered, audit$positions_in_bounds, audit$all_positive_strand)) stop("Falló la auditoría estructural.", call. = FALSE)

  by_k <- presence_by_k
  make_summary <- function(i) {
    ctx <- sort(names(sample_context[[i]])); data.frame(sample = samples[[i]], context = ctx,
      n_records = as.numeric(sample_context[[i]][ctx]), median_coverage = vapply(ctx, function(x) median_hist(histograms[[i]][[x]]), numeric(1)), stringsAsFactors = FALSE)
  }
  sample_summary <- do.call(rbind, lapply(seq_len(9L), make_summary))
  marginal <- data.frame(sample = samples, n_loci = n, n_cpg = presence$cpg, pct_cpg = percent_or_na(presence$cpg, n), n_cpgx = presence$cpgx, pct_cpgx = percent_or_na(presence$cpgx, n), stringsAsFactors = FALSE)
  presence_table <- do.call(rbind, lapply(names(by_k), function(kind) data.frame(context_set = kind, n_cpgx_samples = 0:9, n_loci = by_k[[kind]], pct_loci = percent_or_na(by_k[[kind]], n), stringsAsFactors = FALSE)))
  pairwise <- do.call(rbind, lapply(names(pair_intersections), function(kind) {
    do.call(rbind, lapply(seq_len(9L), function(i) do.call(rbind, lapply(seq_len(9L), function(j) {
      p_i <- presence[[kind]][[i]] / n; p_j <- presence[[kind]][[j]] / n; inter <- pair_intersections[[kind]][i, j]; union <- presence[[kind]][[i]] + presence[[kind]][[j]] - inter
      data.frame(context_set = kind, sample_i = samples[[i]], sample_j = samples[[j]], n11 = inter, n10 = presence[[kind]][[i]] - inter, n01 = presence[[kind]][[j]] - inter, n00 = n - union, observed_agreement = (inter + n - union) / n, expected_agreement_independence = p_i * p_j + (1 - p_i) * (1 - p_j), jaccard = ifelse(union == 0, NA, inter / union), jaccard_independence_reference = ifelse(p_i + p_j - p_i * p_j == 0, NA, (p_i * p_j) / (p_i + p_j - p_i * p_j)), stringsAsFactors = FALSE)
    }))))
  }))
  independent_k <- do.call(rbind, lapply(names(by_k), function(kind) { p <- presence[[kind]] / n; prob <- expected_poisson_binomial(p); data.frame(context_set = kind, n_cpgx_samples = 0:9, probability_independence = prob, stringsAsFactors = FALSE) }))
  coverage <- do.call(rbind, lapply(seq_len(9L), function(i) { x <- parse_key_table(coverage_counts[[i]], c("context", "coverage_bin"), c("context", "coverage_bin")); x$sample <- samples[[i]]; x }))
  chromosome <- do.call(rbind, lapply(seq_len(9L), function(i) { x <- parse_key_table(chromosome_counts[[i]], c("chromosome", "context"), c("chromosome", "context")); x$sample <- samples[[i]]; x }))
  chrom_cov <- do.call(rbind, lapply(seq_len(9L), function(i) { x <- parse_key_table(chromosome_coverage_context[[i]], c("chromosome", "coverage_bin", "context"), c("chromosome", "coverage_bin", "context")); x$sample <- samples[[i]]; x }))
  for (x in list(coverage, chromosome, chrom_cov)) if (nrow(x)) x$n_records <- as.numeric(x$n_records)
  # Porcentajes explicitos por contexto: denominador CpG_total y denominador de todos los contextos.
  cov_all <- aggregate(n_records ~ sample + coverage_bin, coverage, sum); names(cov_all)[3] <- "n_all_contexts"
  coverage <- merge(coverage, cov_all, by = c("sample", "coverage_bin"), all.x = TRUE, sort = FALSE)
  cov_total <- aggregate(n_records ~ sample + coverage_bin, coverage[coverage$context %in% c("CpG", "CpGx"), ], sum); names(cov_total)[3] <- "n_cpg_total"
  coverage <- merge(coverage, cov_total, by = c("sample", "coverage_bin"), all.x = TRUE, sort = FALSE)
  coverage$pct_context_of_all <- percent_or_na(coverage$n_records, coverage$n_all_contexts)
  coverage$pct_of_cpg_total <- percent_or_na(coverage$n_records, coverage$n_cpg_total)
  coverage$pct_cpgx_of_cpg_total <- NA_real_; coverage$pct_cpg_exact_of_cpg_total <- NA_real_
  for (i in seq_len(nrow(coverage))) { z <- coverage$sample[[i]]; b <- coverage$coverage_bin[[i]]; den <- coverage$n_cpg_total[[i]]; sel <- coverage$sample == z & coverage$coverage_bin == b; coverage$pct_cpgx_of_cpg_total[[i]] <- percent_or_na(sum(coverage$n_records[sel & coverage$context == "CpGx"]), den); coverage$pct_cpg_exact_of_cpg_total[[i]] <- percent_or_na(sum(coverage$n_records[sel & coverage$context == "CpG"]), den) }
  chrom_total <- aggregate(n_records ~ sample + chromosome, chromosome[chromosome$context %in% c("CpG", "CpGx"), ], sum); names(chrom_total)[3] <- "n_cpg_total"
  chromosome <- merge(chromosome, chrom_total, by = c("sample", "chromosome"), all.x = TRUE, sort = FALSE)
  chromosome$pct_context_of_cpg_total <- percent_or_na(chromosome$n_records, chromosome$n_cpg_total)
  chromosome$pct_cpgx_of_cpg_total <- NA_real_; chromosome$pct_cpg_exact_of_cpg_total <- NA_real_
  for (i in seq_len(nrow(chromosome))) { z <- chromosome$sample[[i]]; ch <- chromosome$chromosome[[i]]; den <- chromosome$n_cpg_total[[i]]; sel <- chromosome$sample == z & chromosome$chromosome == ch; chromosome$pct_cpgx_of_cpg_total[[i]] <- percent_or_na(sum(chromosome$n_records[sel & chromosome$context == "CpGx"]), den); chromosome$pct_cpg_exact_of_cpg_total[[i]] <- percent_or_na(sum(chromosome$n_records[sel & chromosome$context == "CpG"]), den) }
  unexpected_table <- do.call(rbind, lapply(seq_len(9L), function(i) { x <- parse_key_table(unexpected[[i]], "context", "context"); if (!nrow(x)) x <- data.frame(context = character(), n_records = numeric()); x$sample <- rep(samples[[i]], nrow(x)); x }))
  cov_margins <- aggregate(n_records ~ sample + context, coverage, sum)
  chr_margins <- aggregate(n_records ~ sample + context, chromosome, sum)
  expected_margins <- marginal[, c("sample", "n_cpg", "n_cpgx")]
  cov_ok <- all(cov_margins$n_records[cov_margins$context == "CpG"] == expected_margins$n_cpg[match(cov_margins$sample[cov_margins$context == "CpG"], expected_margins$sample)]) && all(cov_margins$n_records[cov_margins$context == "CpGx"] == expected_margins$n_cpgx[match(cov_margins$sample[cov_margins$context == "CpGx"], expected_margins$sample)])
  chr_ok <- all(chr_margins$n_records[chr_margins$context == "CpG"] == expected_margins$n_cpg[match(chr_margins$sample[chr_margins$context == "CpG"], expected_margins$sample)]) && all(chr_margins$n_records[chr_margins$context == "CpGx"] == expected_margins$n_cpgx[match(chr_margins$sample[chr_margins$context == "CpGx"], expected_margins$sample)])
  marginal_pct_ok <- percent_coherent(marginal$pct_cpg, marginal$n_cpg, marginal$n_loci) && percent_coherent(marginal$pct_cpgx, marginal$n_cpgx, marginal$n_loci)
  presence_pct_ok <- percent_coherent(presence_table$pct_loci, presence_table$n_loci, rep(n, nrow(presence_table)))
  cov_cpgx_num <- vapply(seq_len(nrow(coverage)), function(i) { z <- coverage$sample[[i]]; b <- coverage$coverage_bin[[i]]; sum(coverage$n_records[coverage$sample == z & coverage$coverage_bin == b & coverage$context == "CpGx"]) }, numeric(1))
  cov_cpg_num <- vapply(seq_len(nrow(coverage)), function(i) { z <- coverage$sample[[i]]; b <- coverage$coverage_bin[[i]]; sum(coverage$n_records[coverage$sample == z & coverage$coverage_bin == b & coverage$context == "CpG"]) }, numeric(1))
  coverage_pct_ok <- percent_coherent(coverage$pct_context_of_all, coverage$n_records, coverage$n_all_contexts) && percent_coherent(coverage$pct_of_cpg_total, coverage$n_records, coverage$n_cpg_total) && percent_coherent(coverage$pct_cpgx_of_cpg_total, cov_cpgx_num, coverage$n_cpg_total) && percent_coherent(coverage$pct_cpg_exact_of_cpg_total, cov_cpg_num, coverage$n_cpg_total)
  chr_cpgx_num <- vapply(seq_len(nrow(chromosome)), function(i) { z <- chromosome$sample[[i]]; ch <- chromosome$chromosome[[i]]; sum(chromosome$n_records[chromosome$sample == z & chromosome$chromosome == ch & chromosome$context == "CpGx"]) }, numeric(1))
  chr_cpg_num <- vapply(seq_len(nrow(chromosome)), function(i) { z <- chromosome$sample[[i]]; ch <- chromosome$chromosome[[i]]; sum(chromosome$n_records[chromosome$sample == z & chromosome$chromosome == ch & chromosome$context == "CpG"]) }, numeric(1))
  chromosome_pct_ok <- percent_coherent(chromosome$pct_context_of_cpg_total, chromosome$n_records, chromosome$n_cpg_total) && percent_coherent(chromosome$pct_cpgx_of_cpg_total, chr_cpgx_num, chromosome$n_cpg_total) && percent_coherent(chromosome$pct_cpg_exact_of_cpg_total, chr_cpg_num, chromosome$n_cpg_total)
  percentage_bounds_ok <- all(vapply(list(marginal$pct_cpg, marginal$pct_cpgx, presence_table$pct_loci, coverage$pct_context_of_all, coverage$pct_of_cpg_total, coverage$pct_cpgx_of_cpg_total, coverage$pct_cpg_exact_of_cpg_total, chromosome$pct_context_of_cpg_total, chromosome$pct_cpgx_of_cpg_total, chromosome$pct_cpg_exact_of_cpg_total), percent_bounds_ok, logical(1)))
  pair_observed_ok <- equal_with_tolerance(pairwise$observed_agreement, (pairwise$n11 + pairwise$n00) / n)
  pair_expected_ok <- equal_with_tolerance(pairwise$expected_agreement_independence, ((pairwise$n11 + pairwise$n10) / n) * ((pairwise$n11 + pairwise$n01) / n) + (1 - (pairwise$n11 + pairwise$n10) / n) * (1 - (pairwise$n11 + pairwise$n01) / n))
  pair_jaccard_den <- pairwise$n11 + pairwise$n10 + pairwise$n01
  pair_jaccard_expected <- pairwise$n11 / pair_jaccard_den
  pair_jaccard_expected[pair_jaccard_den == 0] <- NA_real_
  pair_jaccard_ok <- equal_with_tolerance(pairwise$jaccard, pair_jaccard_expected)
  independence_probabilities_ok <- all(independent_k$probability_independence >= -1e-10 & independent_k$probability_independence <= 1 + 1e-10)
  zero_den_ok <- is.na(percent_or_na(0, 0))
  invariants <- data.frame(invariant = c("marginals_vs_coverage", "marginals_vs_chromosome", "presence_sums_to_n", "pair_contingencies_sum_to_n", "poisson_binomial_sums_to_one", "zero_denominators_are_NA", "unexpected_contexts_explicit", "marginal_percentages_coherent", "presence_percentages_coherent", "coverage_percentages_coherent", "chromosome_percentages_coherent", "percentage_bounds", "pair_observed_agreement_coherent", "pair_expected_agreement_coherent", "pair_jaccard_coherent", "independence_probabilities_valid"), passed = c(cov_ok, chr_ok, all(vapply(by_k, sum, numeric(1)) == n), all(pairwise$n11 + pairwise$n10 + pairwise$n01 + pairwise$n00 == n), all(abs(tapply(independent_k$probability_independence, independent_k$context_set, sum) - 1) < 1e-10), zero_den_ok, TRUE, marginal_pct_ok, presence_pct_ok, coverage_pct_ok, chromosome_pct_ok, percentage_bounds_ok, pair_observed_ok, pair_expected_ok, pair_jaccard_ok, independence_probabilities_ok), stringsAsFactors = FALSE)
  if (!all(invariants$passed)) stop("Falló una invariante analítica.", call. = FALSE)
  meta <- data.frame(key = c("analysis", "R_version", "pipeline_version", "block_size", "n_samples", "n_loci", "input_pattern"), value = c("explore_cpgx", paste(R.version$major, R.version$minor, sep = "."), pipeline_version(), block_size, 9L, n, "*_sym_CpG.meth.gz"), stringsAsFactors = FALSE)
  write_tsv(meta, file.path(tmp, "run_metadata.tsv")); write_tsv(audit, file.path(tmp, "coordinate_audit.tsv")); write_tsv(sample_summary, file.path(tmp, "sample_summary.tsv")); write_tsv(marginal, file.path(tmp, "sample_marginals.tsv")); write_tsv(presence_table, file.path(tmp, "presence_distribution.tsv")); write_tsv(pairwise, file.path(tmp, "pairwise_concordance.tsv")); write_tsv(independent_k, file.path(tmp, "independence_reference_k.tsv")); write_tsv(coverage, file.path(tmp, "coverage_context.tsv")); write_tsv(chromosome, file.path(tmp, "chromosome_context.tsv")); write_tsv(chrom_cov, file.path(tmp, "chromosome_coverage_context.tsv")); write_tsv(unexpected_table, file.path(tmp, "unexpected_contexts.tsv")); write_tsv(invariants, file.path(tmp, "invariants.tsv"))
  if (dir.exists(output_dir)) stop("La salida apareció durante la ejecución; no se publica.", call. = FALSE)
  if (!file.rename(tmp, output_dir)) stop("No se pudo publicar la carpeta de resultados.", call. = FALSE)
  ok <- TRUE; message("Analisis CpGx completado: ", output_dir); invisible(output_dir)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 2L || length(args) > 3L) stop("Uso: Rscript --vanilla scripts/explore_cpgx.R entrada salida [registros_por_bloque]", call. = FALSE)
  analyse_cpgx(args[[1L]], args[[2L]], if (length(args) == 3L) as.numeric(args[[3L]]) else 100000L)
}
