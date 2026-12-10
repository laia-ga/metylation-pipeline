#!/usr/bin/env Rscript

# Visualizacion del QC exploratorio de metilacion.
# Solo R base; compatible con R 4.0.4.
# Lee exclusivamente las tablas resumidas producidas por qc_methylation.R.

plot_contexts <- c("CpG", "CpGx", "both")
plot_coverage_bins <- c("1_4", "5_9", "10_19", "20_49", "50_99", "ge100")
plot_all_coverage_bins <- c("0", plot_coverage_bins)
plot_coverage_labels <- c("1-4", "5-9", "10-19", "20-49", "50-99", ">=100")
plot_methylation_bins <- c(
  "exact_0",
  vapply(0:99, function(i) paste0(
    if (i == 0L) "(" else "[",
    sprintf("%.2f", i / 100), ",", sprintf("%.2f", (i + 1L) / 100), ")"
  ), character(1)),
  "exact_1"
)

plot_colors <- c(
  CpG = "#0072B2", CpGx = "#D55E00", both = "#009E73",
  locus = "#0072B2", weighted = "#D55E00",
  exact_0 = "#009E73", exact_1 = "#D55E00", sum = "#7B3294"
)

required_columns <- list(
  summary = c("sample", "context", "coverage_bin", "n_records",
              "n_zero_coverage", "pct_zero_coverage", "n_positive_coverage",
              "total_coverage", "mean_methylation_locus",
              "mean_methylation_coverage_weighted", "n_exact_0", "pct_exact_0",
              "n_intermediate", "pct_intermediate", "n_exact_1", "pct_exact_1"),
  distribution = c("sample", "context", "methylation_bin", "n_loci"),
  by_coverage = c("sample", "context", "coverage_bin", "n_records",
                  "n_zero_coverage", "pct_zero_coverage", "n_positive_coverage",
                  "total_coverage", "mean_methylation_locus",
                  "mean_methylation_coverage_weighted", "n_exact_0", "pct_exact_0",
                  "n_intermediate", "pct_intermediate", "n_exact_1", "pct_exact_1"),
  distribution_by_coverage = c("sample", "context", "coverage_bin",
                               "methylation_bin", "n_loci")
)

read_qc_table <- function(path, table_name) {
  if (!file.exists(path) || dir.exists(path))
    stop("No existe la tabla de QC: ", path, call. = FALSE)
  tabla <- read.delim(path, header = TRUE, sep = "\t", quote = "",
                      comment.char = "", check.names = FALSE,
                      na.strings = "NA", stringsAsFactors = FALSE)
  expected <- required_columns[[table_name]]
  if (!identical(names(tabla), expected))
    stop("Columnas inesperadas en ", table_name, ": ", path, call. = FALSE)
  tabla
}

key_string <- function(tabla, columnas) {
  do.call(paste, c(lapply(tabla[columnas], as.character), sep = "\r"))
}

assert_unique_keys <- function(tabla, columnas, table_name) {
  claves <- key_string(tabla, columnas)
  if (anyNA(claves) || anyDuplicated(claves))
    stop("Claves ausentes o repetidas en ", table_name, call. = FALSE)
}

assert_nonnegative <- function(x, label) {
  if (anyNA(x) || any(!is.finite(x)) || any(x < 0))
    stop("Valores invalidos en ", label, call. = FALSE)
}

assert_percent <- function(x, label) {
  if (any(!is.na(x) & (!is.finite(x) | x < 0 | x > 100)))
    stop("Porcentajes invalidos en ", label, call. = FALSE)
}

assert_same <- function(actual, expected, label) {
  if (length(actual) != length(expected) || anyNA(actual) || anyNA(expected) ||
      any(actual != expected))
    stop("Incoherencia en ", label, call. = FALSE)
}

validate_plot_inputs <- function(qc_dir) {
  if (!dir.exists(qc_dir)) stop("La carpeta de QC no existe.", call. = FALSE)
  paths <- c(
    summary = file.path(qc_dir, "sample_methylation_summary.tsv"),
    distribution = file.path(qc_dir, "methylation_distribution.tsv"),
    by_coverage = file.path(qc_dir, "methylation_by_coverage.tsv"),
    distribution_by_coverage = file.path(qc_dir, "methylation_distribution_by_coverage.tsv")
  )
  tables <- lapply(names(paths), function(x) read_qc_table(paths[[x]], x))
  names(tables) <- names(paths)
  summary <- tables$summary; distribution <- tables$distribution
  by_coverage <- tables$by_coverage
  distribution_by_coverage <- tables$distribution_by_coverage

  assert_unique_keys(summary, c("sample", "context"), "sample_methylation_summary.tsv")
  assert_unique_keys(distribution, c("sample", "context", "methylation_bin"),
                     "methylation_distribution.tsv")
  assert_unique_keys(by_coverage, c("sample", "context", "coverage_bin"),
                     "methylation_by_coverage.tsv")
  assert_unique_keys(distribution_by_coverage,
                     c("sample", "context", "coverage_bin", "methylation_bin"),
                     "methylation_distribution_by_coverage.tsv")

  samples <- sort(unique(summary$sample))
  if (!length(samples) || anyNA(samples) || any(!nzchar(samples)))
    stop("No hay identificadores de muestra validos.", call. = FALSE)
  for (tabla in list(distribution, by_coverage, distribution_by_coverage))
    if (!setequal(unique(tabla$sample), samples))
      stop("Las tablas no contienen las mismas muestras.", call. = FALSE)
  if (!setequal(unique(summary$context), plot_contexts) ||
      !setequal(unique(distribution$context), plot_contexts) ||
      !setequal(unique(by_coverage$context), plot_contexts) ||
      !setequal(unique(distribution_by_coverage$context), plot_contexts))
    stop("Se requieren exactamente CpG, CpGx y both.", call. = FALSE)
  if (any(!is.na(summary$coverage_bin)))
    stop("La tabla global no debe tener intervalos de cobertura.", call. = FALSE)
  if (!setequal(unique(by_coverage$coverage_bin), plot_all_coverage_bins) ||
      !setequal(unique(distribution_by_coverage$coverage_bin), plot_all_coverage_bins))
    stop("Intervalos de cobertura incompletos o inesperados.", call. = FALSE)
  if (!setequal(unique(distribution$methylation_bin), plot_methylation_bins) ||
      !setequal(unique(distribution_by_coverage$methylation_bin), plot_methylation_bins))
    stop("Bins de metilacion incompletos o inesperados.", call. = FALSE)

  numeric_columns <- c("n_records", "n_zero_coverage", "n_positive_coverage",
                       "total_coverage", "n_exact_0", "n_intermediate", "n_exact_1")
  for (tabla in list(summary, by_coverage))
    for (column in numeric_columns) assert_nonnegative(tabla[[column]], column)
  assert_nonnegative(distribution$n_loci, "n_loci")
  assert_nonnegative(distribution_by_coverage$n_loci, "n_loci por cobertura")
  percentage_columns <- c("pct_zero_coverage", "pct_exact_0", "pct_intermediate",
                          "pct_exact_1")
  for (tabla in list(summary, by_coverage))
    for (column in percentage_columns) assert_percent(tabla[[column]], column)
  for (tabla in list(summary, by_coverage)) {
    for (column in c("mean_methylation_locus", "mean_methylation_coverage_weighted"))
      if (any(!is.na(tabla[[column]]) &
              (!is.finite(tabla[[column]]) | tabla[[column]] < 0 | tabla[[column]] > 1)))
        stop("Media de metilacion fuera de [0,1]: ", column, call. = FALSE)
  }

  for (sample in samples) for (context in plot_contexts) {
    global <- summary[summary$sample == sample & summary$context == context, , drop = FALSE]
    hist <- distribution[distribution$sample == sample & distribution$context == context, , drop = FALSE]
    by <- by_coverage[by_coverage$sample == sample & by_coverage$context == context, , drop = FALSE]
    hist_cov <- distribution_by_coverage[
      distribution_by_coverage$sample == sample & distribution_by_coverage$context == context,
      , drop = FALSE]
    assert_same(as.character(hist$methylation_bin), plot_methylation_bins,
                "orden de bins global")
    assert_same(sum(as.numeric(hist$n_loci)), as.numeric(global$n_positive_coverage),
                "denominador global")
    assert_same(as.numeric(by$n_records),
                as.numeric(c(by$n_zero_coverage + by$n_positive_coverage)),
                "particion de registros por cobertura")
    assert_same(as.numeric(by$n_positive_coverage),
                as.numeric(vapply(plot_all_coverage_bins, function(bin) {
                  h <- hist_cov[hist_cov$coverage_bin == bin, , drop = FALSE]
                  sum(h$n_loci)
                }, numeric(1))), "denominador por cobertura")
    if (global$n_records != global$n_zero_coverage + global$n_positive_coverage ||
        global$n_positive_coverage != global$n_exact_0 + global$n_intermediate + global$n_exact_1)
      stop("Particion de registros o categorias incoherente.", call. = FALSE)
    if (global$n_positive_coverage == 0 &&
        (!is.na(global$mean_methylation_locus) ||
         !is.na(global$mean_methylation_coverage_weighted)))
      stop("Un grupo sin cobertura positiva debe tener medias NA.", call. = FALSE)
    for (bin in plot_all_coverage_bins) {
      row <- by[by$coverage_bin == bin, , drop = FALSE]
      if (nrow(row) != 1L) stop("Fila de cobertura ausente o repetida.", call. = FALSE)
      h <- hist_cov[hist_cov$coverage_bin == bin, , drop = FALSE]
      assert_same(as.character(h$methylation_bin), plot_methylation_bins,
                  "orden de bins por cobertura")
      if (bin == "0" && (row$n_positive_coverage != 0 || any(h$n_loci != 0) ||
                         !is.na(row$mean_methylation_locus)))
        stop("La cobertura cero no puede aportar metilacion.", call. = FALSE)
    }
  }

  # Los histogramas conjuntos se validan por suma de recuentos, no por
  # promedios de porcentajes ni por reutilizacion de un denominador conjunto.
  for (sample in samples) {
    for (bin in plot_methylation_bins) {
      rows <- distribution[distribution$sample == sample &
                             distribution$methylation_bin == bin, , drop = FALSE]
      both <- rows[rows$context == "both", "n_loci"]
      parts <- rows[rows$context %in% c("CpG", "CpGx"), "n_loci"]
      if (length(both) != 1L || length(parts) != 2L || both != sum(parts))
        stop("Coherencia del histograma global invalida.", call. = FALSE)
      for (coverage_bin in plot_all_coverage_bins) {
        rows_cov <- distribution_by_coverage[
          distribution_by_coverage$sample == sample &
            distribution_by_coverage$coverage_bin == coverage_bin &
            distribution_by_coverage$methylation_bin == bin, , drop = FALSE]
        both_cov <- rows_cov[rows_cov$context == "both", "n_loci"]
        parts_cov <- rows_cov[rows_cov$context %in% c("CpG", "CpGx"), "n_loci"]
        if (length(both_cov) != 1L || length(parts_cov) != 2L ||
            both_cov != sum(parts_cov))
          stop("Coherencia del histograma por cobertura invalida.", call. = FALSE)
      }
    }
  }

  # Coherencia conjunta sin promediar medias ni porcentajes de denominadores distintos.
  for (sample in samples) {
    rows <- summary[summary$sample == sample, , drop = FALSE]
    both <- rows[rows$context == "both", , drop = FALSE]
    for (column in numeric_columns)
      if (both[[column]] != sum(rows[rows$context %in% c("CpG", "CpGx"), column]))
        stop("Coherencia CpG/CpGx/both invalida.", call. = FALSE)
    for (bin in plot_all_coverage_bins) {
      rows_cov <- by_coverage[by_coverage$sample == sample &
                                by_coverage$coverage_bin == bin, , drop = FALSE]
      both_cov <- rows_cov[rows_cov$context == "both", , drop = FALSE]
      for (column in numeric_columns)
        if (both_cov[[column]] != sum(rows_cov[rows_cov$context %in% c("CpG", "CpGx"), column]))
          stop("Coherencia por cobertura invalida.", call. = FALSE)
    }
  }
  list(summary = summary, distribution = distribution, by_coverage = by_coverage,
       distribution_by_coverage = distribution_by_coverage, samples = samples)
}

sample_labels <- function(samples) setNames(sprintf("sample_%02d", seq_along(samples)), samples)

sample_colors <- function(samples) {
  # Palette cualitativa de HCL, reproducible y mas adecuada que rainbow para
  # comparar hasta nueve muestras sin usar los colores como variable biologica.
  setNames(grDevices::hcl.colors(length(samples), palette = "Dark 3"), samples)
}

heatmap_transform <- function(percent, max_percent) {
  scale_max <- if (is.finite(max_percent) && max_percent > 0) max_percent else 1
  log1p(percent) / log1p(scale_max)
}

heatmap_max_percent <- function(tabla) {
  normalized <- normalise_histogram(
    tabla[tabla$coverage_bin %in% plot_coverage_bins, ],
    c("sample", "context", "coverage_bin"))
  values <- normalized$pct_loci[is.finite(normalized$pct_loci)]
  if (length(values)) max(values) else 0
}

heatmap_legend_values <- function(max_percent) {
  if (is.finite(max_percent) && max_percent > 0)
    max_percent * c(0, 0.25, 0.50, 0.75, 1)
  else
    c(0, 0, 0, 0, 0)
}

mean_ylim <- function(values) {
  finite <- values[is.finite(values)]
  if (!length(finite)) return(c(0, 1))
  observed <- range(finite)
  span <- diff(observed)
  margin <- max(0.02, span * 0.20)
  lower <- max(0, observed[1L] - margin)
  upper <- min(1, observed[2L] + margin)
  if (upper <= lower) c(0, 1) else c(lower, upper)
}

normalise_histogram <- function(tabla, columnas) {
  claves <- key_string(tabla, columnas)
  denominadores <- ave(tabla$n_loci, claves, FUN = sum)
  tabla$pct_loci <- NA_real_
  valid <- denominadores > 0
  tabla$pct_loci[valid] <- 100 * tabla$n_loci[valid] / denominadores[valid]
  tabla
}

hist_x_ticks <- c(1, 2, 12, 22, 32, 42, 52, 62, 72, 82, 92, 102)
hist_x_labels <- c("0", "0.01", "0.10", "0.20", "0.30", "0.40", "0.50",
                   "0.60", "0.70", "0.80", "0.90", "1")

setup_hist_axes <- function(ymax) {
  axis(1, at = hist_x_ticks, labels = hist_x_labels, las = 2, cex.axis = 0.7)
  axis(2, las = 1)
  box()
  ylim <- c(0, ymax)
  invisible(ylim)
}

plot_global_distribution <- function(tabla, labels, ymax) {
  normalized <- normalise_histogram(tabla[tabla$context == "both", ], "sample")
  colors <- sample_colors(names(labels))
  plot(NA, xlim = c(1, 102), ylim = c(0, ymax),
       xaxt = "n", yaxt = "n",
       xlab = "Fracci\u00f3n de metilaci\u00f3n", ylab = "Loci cubiertos (%)",
       main = "Distribuci\u00f3n global de metilaci\u00f3n (both)")
  for (sample in unique(normalized$sample)) {
    row <- normalized[normalized$sample == sample, ]
    row <- row[match(plot_methylation_bins, row$methylation_bin), ]
    x <- seq_len(nrow(row))
    lines(x, row$pct_loci, type = "l", col = colors[[sample]], lwd = 1.3)
    points(x[2:101], row$pct_loci[2:101], col = colors[[sample]], pch = 16, cex = 0.3)
    points(x[c(1, 102)], row$pct_loci[c(1, 102)], col = colors[[sample]],
           pch = c(15, 17), cex = 0.8)
  }
  setup_hist_axes(ymax)
  legend("topright", legend = unname(labels[unique(normalized$sample)]),
         col = unname(colors[unique(normalized$sample)]), lty = 1, pch = 16,
         cex = 0.75, bty = "n", title = "Muestra")
}

plot_context_panel <- function(tabla, sample, label, ymax) {
  normalized <- normalise_histogram(
    tabla[tabla$sample == sample & tabla$context %in% c("CpG", "CpGx"), ],
    c("sample", "context"))
  plot(NA, xlim = c(1, 102), ylim = c(0, ymax),
       xaxt = "n", yaxt = "n",
       xlab = "Fracci\u00f3n de metilaci\u00f3n", ylab = "Loci cubiertos (%)",
       main = label)
  for (context in c("CpG", "CpGx")) {
    row <- normalized[normalized$context == context, ]
    row <- row[match(plot_methylation_bins, row$methylation_bin), ]
    x <- seq_len(nrow(row))
    lines(x, row$pct_loci, type = "l", col = plot_colors[[context]], lwd = 1.2)
    points(x[2:101], row$pct_loci[2:101], col = plot_colors[[context]],
           pch = 16, cex = 0.28)
    points(x[c(1, 102)], row$pct_loci[c(1, 102)], col = plot_colors[[context]],
           pch = c(15, 17), cex = 0.75)
  }
  setup_hist_axes(ymax)
}

plot_means <- function(tabla, labels) {
  both <- tabla[tabla$context == "both", ]
  both <- both[match(names(labels), both$sample), ]
  x <- seq_along(labels)
  ylim <- mean_ylim(c(both$mean_methylation_locus,
                      both$mean_methylation_coverage_weighted))
  par(mar = c(9, 4, 3, 1))
  plot(x, both$mean_methylation_locus, type = "n", ylim = ylim,
       xaxt = "n", xlab = "", ylab = "Media de metilaci\u00f3n",
       main = "Medias de metilaci\u00f3n: locus vs. ponderada")
  mtext("Eje Y ampliado; no comienza necesariamente en 0", side = 3,
        line = 0, cex = 0.7, col = "grey30")
  axis(1, at = x, labels = unname(labels), las = 2, cex.axis = 0.75)
  mtext("Muestra", side = 1, line = 7, cex = 0.9)
  lines(x, both$mean_methylation_locus, type = "b", pch = 16,
        col = plot_colors[["locus"]], lty = 1)
  lines(x, both$mean_methylation_coverage_weighted, type = "b", pch = 17,
        col = plot_colors[["weighted"]], lty = 2)
  legend("topright", legend = c("Por locus", "Ponderada por cobertura"),
         pch = c(16, 17), col = plot_colors[c("locus", "weighted")],
         bty = "n", cex = 0.8)
}

plot_mean_coverage_panel <- function(tabla, sample, label) {
  row <- tabla[tabla$sample == sample & tabla$context %in% c("CpG", "CpGx") &
                 tabla$coverage_bin %in% plot_coverage_bins, ]
  x <- seq_along(plot_coverage_bins)
  plot(NA, xlim = c(1, length(plot_coverage_bins)), ylim = c(0, 1),
       xaxt = "n", xlab = "Cobertura", ylab = "Media por locus", main = label)
  axis(1, at = x, labels = plot_coverage_labels, las = 2, cex.axis = 0.7)
  for (context in c("CpG", "CpGx")) {
    values <- row[row$context == context, ]
    values <- values[match(plot_coverage_bins, values$coverage_bin), ]
    lines(x, values$mean_methylation_locus, type = "b", pch = 16,
          col = plot_colors[[context]])
  }
}

plot_extremes_panel <- function(tabla, sample, label) {
  row <- tabla[tabla$sample == sample & tabla$context %in% c("CpG", "CpGx") &
                 tabla$coverage_bin %in% plot_coverage_bins, ]
  x <- seq_along(plot_coverage_bins)
  plot(NA, xlim = c(1, length(plot_coverage_bins)), ylim = c(0, 100), xaxt = "n",
       xlab = "Cobertura", ylab = "Loci cubiertos (%)", main = label)
  axis(1, at = x, labels = plot_coverage_labels, las = 2, cex.axis = 0.7)
  for (context in c("CpG", "CpGx")) {
    values <- row[row$context == context, ]
    values <- values[match(plot_coverage_bins, values$coverage_bin), ]
    lines(x, values$pct_exact_0, type = "b", pch = 16,
          col = plot_colors[["exact_0"]], lty = if (context == "CpG") 1 else 2)
    lines(x, values$pct_exact_1, type = "b", pch = 17,
          col = plot_colors[["exact_1"]], lty = if (context == "CpG") 1 else 2)
    lines(x, values$pct_exact_0 + values$pct_exact_1, type = "b", pch = 15,
          col = plot_colors[["sum"]], lty = if (context == "CpG") 1 else 2)
  }
}

draw_context_legend <- function() {
  plot.new()
  legend("center", legend = c("CpG", "CpGx"),
         col = plot_colors[c("CpG", "CpGx")], lty = 1, pch = 16,
         title = "Contexto", bty = "n", horiz = TRUE, cex = 0.85)
}

draw_extreme_legend <- function() {
  plot.new()
  legend("center", legend = c("0", "1", "0 + 1", "CpG", "CpGx"),
         col = c(plot_colors[c("exact_0", "exact_1", "sum")], "black", "black"),
         pch = c(16, 17, 15, NA, NA), lty = c(0, 0, 0, 1, 2),
         title = "Color: categor\u00eda; l\u00ednea: contexto",
         bty = "n", horiz = TRUE, cex = 0.75)
}

plot_heatmap <- function(tabla, sample, context, label, max_percent) {
  row <- tabla[tabla$sample == sample & tabla$context == context &
                 tabla$coverage_bin %in% plot_coverage_bins, ]
  row <- normalise_histogram(row, c("sample", "context", "coverage_bin"))
  z <- matrix(NA_real_, nrow = length(plot_methylation_bins),
              ncol = length(plot_coverage_bins))
  for (j in seq_along(plot_coverage_bins)) {
    values <- row[row$coverage_bin == plot_coverage_bins[[j]], ]
    values <- values[match(plot_methylation_bins, values$methylation_bin), ]
    z[, j] <- values$pct_loci
  }
  if (all(is.na(z))) {
    plot.new()
    title(main = paste(label, "sin observaciones"))
    return(invisible(NULL))
  }
  heatmap_colors <- c("#BDBDBD",
                      grDevices::hcl.colors(100, palette = "YlGnBu"))
  display_z <- heatmap_transform(z, max_percent)
  image(x = seq_along(plot_coverage_bins), y = seq_along(plot_methylation_bins),
        z = t(display_z), col = heatmap_colors,
        zlim = c(0, 1), axes = FALSE, xlab = "Cobertura",
        ylab = "Fracci\u00f3n de metilaci\u00f3n", main = label)
  axis(1, at = seq_along(plot_coverage_bins), labels = plot_coverage_labels,
       las = 2, cex.axis = 0.7)
  axis(2, at = hist_x_ticks, labels = hist_x_labels, las = 1, cex.axis = 0.65)
  box()
}

draw_heatmap_legend <- function(max_percent) {
  values <- heatmap_legend_values(max_percent)
  heatmap_colors <- c("#BDBDBD",
                      grDevices::hcl.colors(100, palette = "YlGnBu"))
  fills <- heatmap_colors[round(heatmap_transform(values, max_percent) * 100) + 1L]
  labels <- formatC(values, format = "fg", digits = 4)
  plot.new()
  legend("center", legend = c(labels, "gris: frecuencia 0", "blanco: sin observaciones"),
         fill = c(fills, "#BDBDBD", "white"),
         title = "% loci; color = log1p(p)/log1p(max)",
         bty = "n", horiz = TRUE, cex = 0.65)
}

open_png <- function(filename, width, height, res = 160) {
  if (.Platform$OS.type == "unix" && !isTRUE(capabilities("cairo")))
    stop("La generacion PNG en Unix requiere una compilacion de R con Cairo.",
         call. = FALSE)
  if (isTRUE(capabilities("cairo")))
    png(filename, width = width, height = height, res = res, type = "cairo-png")
  else
    png(filename, width = width, height = height, res = res)
}

save_single_plot <- function(path_base, draw, width = 10, height = 7) {
  pdf(paste0(path_base, ".pdf"), width = width, height = height, onefile = TRUE)
  tryCatch(draw(), finally = dev.off())
  open_png(paste0(path_base, ".png"), width = width * 160,
           height = height * 160, res = 160)
  tryCatch(draw(), finally = dev.off())
}

plot_qc_methylation <- function(qc_dir, output_dir) {
  if (dir.exists(output_dir)) stop("La salida ya existe; use una carpeta nueva.", call. = FALSE)
  if (!dir.exists(dirname(output_dir)))
    stop("La carpeta padre de salida no existe.", call. = FALSE)
  data <- validate_plot_inputs(qc_dir)
  samples <- data$samples
  labels <- sample_labels(samples)
  tmp <- tempfile(paste0(".", basename(output_dir), ".tmp-"), dirname(output_dir))
  dir.create(tmp)
  ok <- FALSE
  on.exit(if (dir.exists(tmp) && !ok) unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

  global <- normalise_histogram(data$distribution[data$distribution$context == "both", ], "sample")
  global_ymax <- max(1, max(global$pct_loci, na.rm = TRUE) * 1.1)
  save_single_plot(file.path(tmp, "global_methylation_distribution_both"),
                   function() plot_global_distribution(data$distribution, labels, global_ymax))

  context <- normalise_histogram(
    data$distribution[data$distribution$context %in% c("CpG", "CpGx"), ],
    c("sample", "context"))
  context_ymax <- max(1, max(context$pct_loci, na.rm = TRUE) * 1.1)
  save_single_plot(file.path(tmp, "methylation_distribution_CpG_vs_CpGx"), function() {
    n_rows <- ceiling(length(samples) / 3)
    panel_ids <- matrix(seq_len(n_rows * 3), nrow = n_rows, ncol = 3, byrow = TRUE)
    layout(rbind(panel_ids, rep(n_rows * 3 + 1, 3)),
           heights = c(rep(1, n_rows), 0.25))
    par(mar = c(4, 4, 2, 1))
    for (sample in samples) plot_context_panel(data$distribution, sample, labels[[sample]], context_ymax)
    par(mar = c(0, 0, 0, 0))
    draw_context_legend()
  })

  save_single_plot(file.path(tmp, "methylation_means_locus_vs_coverage_weighted"),
                   function() plot_means(data$summary, labels))

  save_single_plot(file.path(tmp, "methylation_mean_by_coverage"), function() {
    n_rows <- ceiling(length(samples) / 3)
    panel_ids <- matrix(seq_len(n_rows * 3), nrow = n_rows, ncol = 3, byrow = TRUE)
    layout(rbind(panel_ids, rep(n_rows * 3 + 1, 3)),
           heights = c(rep(1, n_rows), 0.25))
    par(mar = c(4, 4, 2, 1))
    for (sample in samples) plot_mean_coverage_panel(data$by_coverage, sample, labels[[sample]])
    par(mar = c(0, 0, 0, 0))
    draw_context_legend()
  })

  save_single_plot(file.path(tmp, "methylation_extremes_by_coverage"), function() {
    n_rows <- ceiling(length(samples) / 3)
    panel_ids <- matrix(seq_len(n_rows * 3), nrow = n_rows, ncol = 3, byrow = TRUE)
    layout(rbind(panel_ids, rep(n_rows * 3 + 1, 3)),
           heights = c(rep(1, n_rows), 0.30))
    par(mar = c(4, 4, 2, 1))
    for (sample in samples) plot_extremes_panel(data$by_coverage, sample, labels[[sample]])
    par(mar = c(0, 0, 0, 0))
    draw_extreme_legend()
  })

  max_heatmap_percent <- heatmap_max_percent(data$distribution_by_coverage)
  pdf(file.path(tmp, "methylation_heatmaps_by_coverage.pdf"), width = 11, height = 10,
      onefile = TRUE)
  tryCatch({
    for (sample in samples) {
      layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE),
             heights = c(1, 0.25))
      par(mar = c(5, 6, 3, 2))
      for (context_name in c("CpG", "CpGx"))
        plot_heatmap(data$distribution_by_coverage, sample, context_name,
                     paste(labels[[sample]], context_name), max_heatmap_percent)
      par(mar = c(0, 0, 0, 0))
      draw_heatmap_legend(max_heatmap_percent)
    }
  }, finally = dev.off())
  open_png(file.path(tmp, "methylation_heatmaps_by_coverage.png"),
           width = 3000, height = max(1800, 620 * length(samples) + 300), res = 160)
  tryCatch({
    panel_ids <- matrix(seq_len(2 * length(samples)), ncol = 2, byrow = TRUE)
    layout(rbind(panel_ids, c(2 * length(samples) + 1, 2 * length(samples) + 1)),
           heights = c(rep(1, length(samples)), 0.35))
    par(mar = c(5, 6, 3, 2))
    for (sample in samples)
      for (context_name in c("CpG", "CpGx"))
        plot_heatmap(data$distribution_by_coverage, sample, context_name,
                     paste(labels[[sample]], context_name), max_heatmap_percent)
    par(mar = c(0, 0, 0, 0))
    draw_heatmap_legend(max_heatmap_percent)
  }, finally = dev.off())

  if (dir.exists(output_dir) || !file.rename(tmp, output_dir))
    stop("No se pudo publicar la carpeta de figuras.", call. = FALSE)
  ok <- TRUE
  message("Figuras de QC de metilacion generadas: ", output_dir)
  invisible(output_dir)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L)
    stop("Uso: Rscript --vanilla scripts/plot_qc_methylation.R qc_dir output_dir",
         call. = FALSE)
  plot_qc_methylation(args[[1L]], args[[2L]])
}
