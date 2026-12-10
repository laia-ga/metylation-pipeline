#!/usr/bin/env Rscript
# Pruebas sintéticas del modulo de visualizacion de QC.
# Ejecutar desde la raiz: Rscript --vanilla scripts/17_test_plot_qc_methylation.R

source("scripts/qc_methylation.R")
source("scripts/plot_qc_methylation.R")

expect_error <- function(expr, label) {
  failed <- FALSE
  tryCatch(force(expr), error = function(e) failed <<- TRUE)
  if (!failed) stop("No se detecto el error esperado: ", label, call. = FALSE)
}

expect_true <- function(condition, label) {
  if (!isTRUE(condition)) stop("Fallo: ", label, call. = FALSE)
}

run_plot_tests <- function() {
  root <- tempfile("plot_qc_methylation_test_")
  dir.create(root)
  input <- file.path(root, "input")
  dir.create(input)
  on.exit(unlink(root, recursive = TRUE, force = TRUE), add = TRUE)

  write_meth <- function(name, lines) {
    con <- gzfile(file.path(input, name), "wt")
    writeLines(lines, con)
    close(con)
  }
  write_meth("sample_a_sym_CpG.meth.gz", c(
    "#chr1 1000", "chr1 0 + CpG 0 0", "chr1 1 + CpG 0.25 2",
    "chr1 2 + CpG 0.5 10", "chr1 3 + CpG 1 4",
    "chr1 4 + CpGx 0.01 1", "chr1 5 + CpGx 0.99 100",
    "chr1 6 + CHH 0.5 3"
  ))
  write_meth("sample_b_sym_CpG.meth.gz", c(
    "#chr1 1000", "chr1 10 + CpG 0.2 5", "chr1 11 + CpGx 0.8 5"
  ))

  qc_dir <- file.path(root, "qc")
  qc_methylation(input, qc_dir, block_size = 2L)
  figure_dir <- file.path(root, "figures")
  before_distribution <- read.delim(file.path(qc_dir, "methylation_distribution.tsv"),
                                    sep = "\t", stringsAsFactors = FALSE)
  before_stratified <- read.delim(
    file.path(qc_dir, "methylation_distribution_by_coverage.tsv"),
    sep = "\t", stringsAsFactors = FALSE)
  plot_qc_methylation(qc_dir, figure_dir)

  expected_files <- c(
    "global_methylation_distribution_both.pdf",
    "global_methylation_distribution_both.png",
    "methylation_distribution_CpG_vs_CpGx.pdf",
    "methylation_distribution_CpG_vs_CpGx.png",
    "methylation_means_locus_vs_coverage_weighted.pdf",
    "methylation_means_locus_vs_coverage_weighted.png",
    "methylation_mean_by_coverage.pdf", "methylation_mean_by_coverage.png",
    "methylation_extremes_by_coverage.pdf", "methylation_extremes_by_coverage.png",
    "methylation_heatmaps_by_coverage.pdf", "methylation_heatmaps_by_coverage.png"
  )
  expect_true(all(file.exists(file.path(figure_dir, expected_files))),
              "generacion de PDF y PNG")
  expect_true(all(file.info(file.path(figure_dir, expected_files))$size > 0),
              "figuras no vacias")
  after_distribution <- read.delim(file.path(qc_dir, "methylation_distribution.tsv"),
                                   sep = "\t", stringsAsFactors = FALSE)
  after_stratified <- read.delim(
    file.path(qc_dir, "methylation_distribution_by_coverage.tsv"),
    sep = "\t", stringsAsFactors = FALSE)
  expect_true(identical(before_distribution$n_loci, after_distribution$n_loci) &&
                identical(before_stratified$n_loci, after_stratified$n_loci),
              "las figuras no modifican las frecuencias")

  validated <- validate_plot_inputs(qc_dir)
  distribution <- validated$distribution
  distribution_by_coverage <- validated$distribution_by_coverage

  # Normalizacion global: cada muestra/contexto suma 100 solo cuando hay loci.
  global <- normalise_histogram(distribution, c("sample", "context"))
  for (sample in validated$samples) for (context in plot_contexts) {
    group <- global[global$sample == sample & global$context == context, ]
    denominator <- sum(group$n_loci)
    if (denominator > 0)
      expect_true(abs(sum(group$pct_loci) - 100) < 1e-10,
                  "normalizacion global por denominador positivo")
    else
      expect_true(all(is.na(group$pct_loci)), "grupo global sin observaciones")
  }

  # Normalizacion estratificada: el denominador es muestra-contexto-cobertura.
  stratified <- normalise_histogram(
    distribution_by_coverage[distribution_by_coverage$coverage_bin %in% plot_coverage_bins, ],
    c("sample", "context", "coverage_bin"))
  for (sample in validated$samples) for (context in c("CpG", "CpGx"))
    for (coverage_bin in plot_coverage_bins) {
      group <- stratified[stratified$sample == sample & stratified$context == context &
                            stratified$coverage_bin == coverage_bin, ]
      denominator <- sum(group$n_loci)
      if (denominator > 0)
        expect_true(abs(sum(group$pct_loci) - 100) < 1e-10,
                    "normalizacion por cobertura")
      else
        expect_true(all(is.na(group$pct_loci)), "cobertura sin observaciones")
    }
  expect_true(identical(plot_coverage_bins,
                        c("1_4", "5_9", "10_19", "20_49", "50_99", "ge100")),
              "orden de intervalos de cobertura")
  expect_true(identical(plot_coverage_labels,
                        c("1-4", "5-9", "10-19", "20-49", "50-99", ">=100")),
              "etiquetas legibles de cobertura")
  expect_true(identical(plot_methylation_bins[1L], "exact_0") &&
                identical(plot_methylation_bins[length(plot_methylation_bins)], "exact_1"),
              "extremos separados de bins interiores")
  colors_a <- sample_colors(validated$samples)
  colors_b <- sample_colors(sort(validated$samples))
  expect_true(identical(colors_a, colors_b) &&
                length(unique(colors_a)) == length(validated$samples),
              "colores deterministas y distintos")
  expect_true(isTRUE(all.equal(heatmap_transform(c(0, 25, 100), 100),
                               log1p(c(0, 25, 100)) / log1p(100))),
              "transformacion cromatica monotona")
  reduced_ylim <- mean_ylim(c(0.49, 0.50, 0.51))
  expect_true(reduced_ylim[1L] > 0 && reduced_ylim[2L] < 1,
              "rango dinamico para medias cercanas")

  # Cobertura cero no entra en las distribuciones ni en sus denominadores.
  zero <- validated$by_coverage[validated$by_coverage$coverage_bin == "0", ]
  expect_true(all(zero$n_positive_coverage == 0 & is.na(zero$mean_methylation_locus)),
              "exclusion de cobertura cero")
  expect_true(all(distribution_by_coverage$n_loci[
    distribution_by_coverage$coverage_bin == "0"] == 0),
    "histograma de cobertura cero vacio")

  # La validacion rechaza claves repetidas, columnas ausentes y sobrescritura.
  duplicate_dir <- file.path(root, "qc_duplicate")
  dir.create(duplicate_dir)
  file.copy(list.files(qc_dir, full.names = TRUE), duplicate_dir, overwrite = TRUE)
  duplicate <- read.delim(file.path(duplicate_dir, "methylation_distribution.tsv"),
                          sep = "\t", stringsAsFactors = FALSE)
  write.table(rbind(duplicate, duplicate[1, ]),
              file.path(duplicate_dir, "methylation_distribution.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  expect_error(plot_qc_methylation(duplicate_dir, file.path(root, "bad_figures")),
               "clave repetida")

  missing_dir <- file.path(root, "qc_missing_column")
  dir.create(missing_dir)
  file.copy(list.files(qc_dir, full.names = TRUE), missing_dir, overwrite = TRUE)
  summary <- read.delim(file.path(missing_dir, "sample_methylation_summary.tsv"),
                        sep = "\t", stringsAsFactors = FALSE)
  names(summary)[1L] <- "wrong_column"
  write.table(summary, file.path(missing_dir, "sample_methylation_summary.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  expect_error(plot_qc_methylation(missing_dir, file.path(root, "bad_figures_2")),
               "columna requerida ausente")
  expect_error(plot_qc_methylation(qc_dir, figure_dir), "salida existente")

  # Escenario de nueve muestras: extremos frecuentes a baja cobertura y
  # frecuencias interiores pequenas en varios intervalos.
  nine_input <- file.path(root, "nine_input")
  dir.create(nine_input)
  write_meth_in <- function(directory, name, lines) {
    con <- gzfile(file.path(directory, name), "wt")
    writeLines(lines, con)
    close(con)
  }
  nine_records <- c(
    "#chr1 1000", "chr1 0 + CpG 0 1", "chr1 1 + CpG 1 1",
    "chr1 2 + CpG 0.005 1", "chr1 3 + CpG 0.25 1",
    "chr1 4 + CpG 0.5 10", "chr1 5 + CpGx 0 2",
    "chr1 6 + CpGx 1 2", "chr1 7 + CpGx 0.005 2",
    "chr1 8 + CpGx 0.75 5", "chr1 9 + CpGx 0.5 20"
  )
  for (sample in sprintf("sample_%02d", seq_len(9L)))
    write_meth_in(nine_input, paste0(sample, "_sym_CpG.meth.gz"), nine_records)
  nine_qc <- file.path(root, "nine_qc")
  qc_methylation(nine_input, nine_qc, block_size = 3L)
  nine_figures <- file.path(root, "nine_figures")
  old_warn <- getOption("warn")
  options(warn = 2)
  tryCatch(plot_qc_methylation(nine_qc, nine_figures),
           finally = options(warn = old_warn))
  expect_true(all(file.exists(file.path(nine_figures, expected_files))),
              "figuras del escenario de nueve muestras")
  nine_distribution <- read.delim(
    file.path(nine_qc, "methylation_distribution_by_coverage.tsv"),
    sep = "\t", stringsAsFactors = FALSE)
  nine_normalized <- normalise_histogram(
    nine_distribution[nine_distribution$coverage_bin %in% plot_coverage_bins, ],
    c("sample", "context", "coverage_bin"))
  nine_max <- heatmap_max_percent(nine_distribution)
  expect_true(isTRUE(all.equal(nine_max, max(nine_normalized$pct_loci, na.rm = TRUE))),
              "maximo comun de porcentajes")
  legend_values <- heatmap_legend_values(nine_max)
  expect_true(legend_values[1L] == 0 && legend_values[length(legend_values)] == nine_max,
              "leyenda en porcentajes originales")
  expect_true(heatmap_transform(1, nine_max) < heatmap_transform(5, nine_max) &&
                heatmap_transform(0, nine_max) == 0 &&
                is.na(heatmap_transform(NA_real_, nine_max)),
              "contraste monotono y tratamiento de cero y NA")

  message("OK: pruebas sintéticas de plot_qc_methylation superadas")
  invisible(TRUE)
}

if (sys.nframe() == 0L) run_plot_tests()
