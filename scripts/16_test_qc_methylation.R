#!/usr/bin/env Rscript
# Desde la raiz: Rscript --vanilla scripts/16_test_qc_methylation.R
source("scripts/qc_methylation.R")

probar_qc_methylation <- function() {
  raiz <- tempfile("qc_methylation_test_")
  dir.create(raiz)
  entrada <- file.path(raiz, "entrada")
  dir.create(entrada)
  escribir <- function(nombre, lineas) {
    ruta <- file.path(entrada, nombre)
    con <- gzfile(ruta, "wt")
    writeLines(lineas, con)
    close(con)
    ruta
  }
  archivo_a <- escribir("muestra_a_sym_CpG.meth.gz", c(
    "#chr1 1000", "chr1 0 + CpG 0 0", "chr1 1 + CpG 0.25 2",
    "chr1 2 + CpG 0.5 10", "chr1 3 + CpG 1 4",
    "chr1 4 + CpGx 0.01 1", "chr1 5 + CpGx 0.99 100",
    "chr1 6 + CHH 0.5 3"
  ))
  archivo_b <- escribir("muestra_b_sym_CpG.meth.gz", c(
    "#chr1 1000", "chr1 10 + CpG 0.2 5", "chr1 11 + CpGx 0.8 5"
  ))
  on.exit(unlink(raiz, recursive = TRUE, force = TRUE), add = TRUE)

  salida_a <- file.path(raiz, "salida_a")
  qc_methylation(entrada, salida_a, block_size = 1)
  resumen <- read.delim(file.path(salida_a, "sample_methylation_summary.tsv"),
                        sep = "\t", stringsAsFactors = FALSE)
  hist <- read.delim(file.path(salida_a, "methylation_distribution.tsv"),
                     sep = "\t", stringsAsFactors = FALSE)
  by_cov <- read.delim(file.path(salida_a, "methylation_by_coverage.tsv"),
                       sep = "\t", stringsAsFactors = FALSE)
  unexpected <- read.delim(file.path(salida_a, "unexpected_contexts.tsv"),
                           sep = "\t", stringsAsFactors = FALSE)
  inv <- read.delim(file.path(salida_a, "invariants.tsv"),
                   sep = "\t", stringsAsFactors = FALSE)
  stopifnot(all(inv$passed), nrow(resumen) == 6L,
            any(unexpected$context == "CHH" & unexpected$n_records == 1))

  a_cpg <- resumen[resumen$sample == "muestra_a" & resumen$context == "CpG", , drop = FALSE]
  a_cpgx <- resumen[resumen$sample == "muestra_a" & resumen$context == "CpGx", , drop = FALSE]
  a_both <- resumen[resumen$sample == "muestra_a" & resumen$context == "both", , drop = FALSE]
  stopifnot(
    a_cpg$n_records == 4, a_cpg$n_zero_coverage == 1,
    a_cpg$n_positive_coverage == 3, a_cpg$total_coverage == 16,
    isTRUE(all.equal(a_cpg$mean_methylation_locus, (0.25 + 0.5 + 1) / 3)),
    isTRUE(all.equal(a_cpg$mean_methylation_coverage_weighted,
                     (0.25 * 2 + 0.5 * 10 + 1 * 4) / 16)),
    a_cpg$n_exact_0 == 0, a_cpg$n_intermediate == 2, a_cpg$n_exact_1 == 1,
    a_cpgx$n_records == 2, a_cpgx$n_zero_coverage == 0,
    isTRUE(all.equal(a_cpgx$mean_methylation_locus, 0.5)),
    isTRUE(all.equal(a_cpgx$mean_methylation_coverage_weighted,
                     (0.01 * 1 + 0.99 * 100) / 101)),
    a_both$n_records == 6, a_both$n_zero_coverage == 1,
    a_both$n_positive_coverage == 5,
    isTRUE(all.equal(a_both$mean_methylation_locus, (0.25 + 0.5 + 1 + 0.01 + 0.99) / 5)),
    isTRUE(all.equal(a_both$mean_methylation_coverage_weighted,
                     (0.25 * 2 + 0.5 * 10 + 1 * 4 + 0.01 + 0.99 * 100) / 117))
  )

  # 0 y 1 son extremos explícitos; 0.01 cae en [0.01,0.02).
  hist_a <- hist[hist$sample == "muestra_a", , drop = FALSE]
  stopifnot(hist_a$n_loci[hist_a$methylation_bin == "exact_0" & hist_a$context == "CpG"] == 0,
            hist_a$n_loci[hist_a$methylation_bin == "exact_1" & hist_a$context == "CpG"] == 1,
            hist_a$n_loci[hist_a$methylation_bin == "[0.01,0.02)" & hist_a$context == "CpGx"] == 1,
            hist_a$n_loci[hist_a$methylation_bin == "[0.99,1.00)" & hist_a$context == "CpGx"] == 1)

  cpg_zero <- by_cov[by_cov$sample == "muestra_a" & by_cov$context == "CpG" &
                       by_cov$coverage_bin == "0", , drop = FALSE]
  stopifnot(nrow(cpg_zero) == 1L, cpg_zero$n_records == 1,
            cpg_zero$n_positive_coverage == 0, is.na(cpg_zero$mean_methylation_locus),
            is.na(cpg_zero$mean_methylation_coverage_weighted))

  # El resultado debe ser independiente del tamaño de bloque y admite varias muestras.
  salida_b <- file.path(raiz, "salida_b")
  qc_methylation(entrada, salida_b, block_size = 100)
  resumen_b <- read.delim(file.path(salida_b, "sample_methylation_summary.tsv"),
                          sep = "\t", stringsAsFactors = FALSE)
  stopifnot(nrow(resumen_b) == 6L,
            isTRUE(all.equal(resumen[resumen$sample == "muestra_a", ],
                             resumen_b[resumen_b$sample == "muestra_a", ])))

  # Un grupo sin cobertura positiva produce NA y no NaN.
  solo_cero <- file.path(raiz, "solo_cero_sym_CpG.meth.gz")
  con <- gzfile(solo_cero, "wt")
  writeLines(c("#chr1 1000", "chr1 20 + CpG 0.7 0"), con)
  close(con)
  entrada_solo <- file.path(raiz, "entrada_solo")
  dir.create(entrada_solo)
  file.copy(solo_cero, file.path(entrada_solo, basename(solo_cero)))
  salida_solo <- file.path(raiz, "salida_solo")
  qc_methylation(entrada_solo, salida_solo, block_size = 1)
  solo <- read.delim(file.path(salida_solo, "sample_methylation_summary.tsv"),
                     sep = "\t", stringsAsFactors = FALSE)
  stopifnot(all(is.na(solo$mean_methylation_locus)),
            all(is.na(solo$mean_methylation_coverage_weighted)),
            all(solo$n_positive_coverage == 0))

  # Entrada inválida: no se publica una salida parcial.
  invalida <- file.path(raiz, "invalida_sym_CpG.meth.gz")
  con <- gzfile(invalida, "wt")
  writeLines(c("#chr1 1000", "chr1 30 + CpG 1.2 2"), con)
  close(con)
  entrada_invalida <- file.path(raiz, "entrada_invalida")
  dir.create(entrada_invalida)
  file.copy(invalida, file.path(entrada_invalida, basename(invalida)))
  salida_invalida <- file.path(raiz, "salida_invalida")
  error <- tryCatch(qc_methylation(entrada_invalida, salida_invalida, 1),
                    error = identity)
  stopifnot(inherits(error, "error"), !dir.exists(salida_invalida))

  # Las invariantes deben detectar resultados alterados deliberadamente.
  fixture <- new_methylation_stat_set()
  fixture_data <- data.frame(
    chr = rep("chr1", 4), position0 = 0:3, strand = rep("+", 4),
    context = c("CpG", "CpG", "CpGx", "CpGx"),
    methylation_fraction = c(0, 0.25, 0.75, 1), coverage = c(0, 4, 2, 2),
    stringsAsFactors = FALSE
  )
  for (context in c("CpG", "CpGx")) {
    part <- fixture_data[fixture_data$context == context, , drop = FALSE]
    fixture[[context]] <- update_reference_stat(fixture[[context]], part)
    fixture[["both"]] <- update_reference_stat(fixture[["both"]], part)
    labels <- as.character(coverage_labels(part$coverage))
    for (bin in coverage_bins) {
      chunk <- part[labels == bin, , drop = FALSE]
      if (nrow(chunk)) {
        fixture[[context]][[bin]] <- update_reference_stat(fixture[[context]][[bin]], chunk)
        fixture[["both"]][[bin]] <- update_reference_stat(fixture[["both"]][[bin]], chunk)
      }
    }
  }
  fixture <- list(synthetic = fixture)
  fixture_summary <- do.call(rbind, lapply(methylation_contexts, function(context)
    summary_row_methylation(fixture[[1]][[context]], "synthetic", context)))
  fixture_by_coverage <- make_methylation_by_coverage(fixture, "synthetic")
  fixture_distribution <- make_methylation_distribution(fixture, "synthetic")
  fixture_distribution_by_coverage <-
    make_methylation_distribution_by_coverage(fixture, "synthetic")
  fixture_structural <- data.frame(
    sample = "synthetic", n_records = 4, positions_ordered = TRUE,
    positions_in_bounds = TRUE, all_positive_strand = TRUE,
    stringsAsFactors = FALSE
  )
  stopifnot(nrow(check_methylation_invariants(
    fixture, fixture_summary, fixture_by_coverage, fixture_distribution,
    fixture_distribution_by_coverage, fixture_structural
  )) > 0L)
  expect_invariant_failure <- function(summary = fixture_summary,
                                       distribution = fixture_distribution) {
    tryCatch({
      check_methylation_invariants(
        fixture, summary, fixture_by_coverage, distribution,
        fixture_distribution_by_coverage, fixture_structural
      )
      FALSE
    }, error = function(e) TRUE)
  }
  bad_mean <- fixture_summary
  bad_mean$mean_methylation_locus[bad_mean$context == "CpG"] <- 0.9
  bad_percent <- fixture_summary
  bad_percent$pct_exact_1[bad_percent$context == "CpGx"] <- 99
  bad_hist <- fixture_distribution
  bad_hist$n_loci[bad_hist$context == "CpGx" & bad_hist$methylation_bin == "exact_1"] <- 0
  stopifnot(expect_invariant_failure(bad_mean),
            expect_invariant_failure(bad_percent),
            expect_invariant_failure(distribution = bad_hist))

  # El contrato de este modulo es *_sym_CpG.meth.gz con hebra positiva.
  rechazar_estructura <- function(nombre, linea, texto_esperado) {
    carpeta <- file.path(raiz, nombre)
    dir.create(carpeta)
    ruta <- file.path(carpeta, paste0(nombre, "_sym_CpG.meth.gz"))
    con <- gzfile(ruta, "wt")
    writeLines(c("#chr1 2", linea), con)
    close(con)
    salida <- file.path(raiz, paste0(nombre, "_salida"))
    fallo <- tryCatch(qc_methylation(carpeta, salida, 1), error = identity)
    stopifnot(inherits(fallo, "error"), !dir.exists(salida),
              grepl(texto_esperado, conditionMessage(fallo), fixed = TRUE))
  }
  rechazar_estructura("desordenada", "chr1 1 + CpG 0.5 1\nchr1 0 + CpG 0.5 1",
                      "orden")
  rechazar_estructura("fuera_rango", "chr1 2 + CpG 0.5 1", "fuera de rango")
  rechazar_estructura("hebra_negativa", "chr1 0 - CpG 0.5 1", "hebra positiva")

  stopifnot(isTRUE(all.equal(percent_or_na(c(1, 2), 4), c(25, 50))),
            isTRUE(all.equal(percent_or_na(1, c(4, 2)), c(25, 50))),
            isTRUE(all.equal(independent_percent(c(1, 2), 4), c(25, 50))),
            is.na(independent_percent(0, 0)))
  message("OK: QC de metilación por bloques, medias, ceros, bins, cobertura, contextos, invariantes y publicación transaccional.")
  invisible(TRUE)
}

if (sys.nframe() == 0L) probar_qc_methylation()
