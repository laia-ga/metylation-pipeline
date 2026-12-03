#!/usr/bin/env Rscript
# Desde la raiz; solo R base, sin renv ni paquetes adicionales.
source("scripts/qc_dnmtools.R")

columnas_resumen_qc_dnmtools <- c(
  "file", "n_CpG", "n_CpGx", "pct_CpGx",
  "CpG_median_coverage", "CpG_pct_coverage_ge5",
  "CpG_pct_coverage_ge10", "CpG_pct_coverage_ge20",
  "CpGx_median_coverage", "CpGx_pct_coverage_ge5",
  "CpGx_pct_coverage_ge10", "CpGx_pct_coverage_ge20"
)

resumir_fila_qc_dnmtools <- function(ruta) {
  tabla <- verificar_qc_dnmtools(ruta)
  fila_contexto <- function(contexto) {
    fila <- tabla[tabla$context == contexto, , drop = FALSE]
    if (!nrow(fila)) {
      return(c(n_records = 0, median_coverage = NA_real_,
               pct_coverage_ge5 = NA_real_, pct_coverage_ge10 = NA_real_,
               pct_coverage_ge20 = NA_real_))
    }
    c(n_records = fila$n_records[[1L]],
      median_coverage = fila$median_coverage[[1L]],
      pct_coverage_ge5 = fila$pct_coverage_ge5[[1L]],
      pct_coverage_ge10 = fila$pct_coverage_ge10[[1L]],
      pct_coverage_ge20 = fila$pct_coverage_ge20[[1L]])
  }
  cpg <- fila_contexto("CpG")
  cpgx <- fila_contexto("CpGx")
  c(file = basename(ruta), n_CpG = cpg[["n_records"]],
    n_CpGx = cpgx[["n_records"]],
    CpG_median_coverage = cpg[["median_coverage"]],
    CpG_pct_coverage_ge5 = cpg[["pct_coverage_ge5"]],
    CpG_pct_coverage_ge10 = cpg[["pct_coverage_ge10"]],
    CpG_pct_coverage_ge20 = cpg[["pct_coverage_ge20"]],
    CpGx_median_coverage = cpgx[["median_coverage"]],
    CpGx_pct_coverage_ge5 = cpgx[["pct_coverage_ge5"]],
    CpGx_pct_coverage_ge10 = cpgx[["pct_coverage_ge10"]],
    CpGx_pct_coverage_ge20 = cpgx[["pct_coverage_ge20"]])
}

resumir_qc_dnmtools <- function(carpeta, salida) {
  if (!is.character(carpeta) || length(carpeta) != 1L || is.na(carpeta) ||
      !dir.exists(carpeta)) {
    stop("La carpeta de resultados no existe: ", carpeta, call. = FALSE)
  }
  if (!is.character(salida) || length(salida) != 1L || is.na(salida) ||
      !nzchar(salida) || dir.exists(salida) || !dir.exists(dirname(salida))) {
    stop("La salida debe ser un archivo en una carpeta existente.", call. = FALSE)
  }
  archivos <- sort(list.files(carpeta, pattern = "\\.qc\\.tsv$",
                              full.names = TRUE, recursive = FALSE))
  if (!length(archivos)) {
    stop("No se encontraron archivos *.qc.tsv en: ", carpeta, call. = FALSE)
  }
  filas <- lapply(archivos, function(ruta) {
    tryCatch(resumir_fila_qc_dnmtools(ruta),
             error = function(e) stop("Archivo ", ruta, ": ",
                                      conditionMessage(e), call. = FALSE))
  })
  valores <- do.call(rbind, filas)
  tabla <- as.data.frame(valores, stringsAsFactors = FALSE, check.names = FALSE)
  for (columna in 2:ncol(tabla)) tabla[[columna]] <- as.numeric(tabla[[columna]])
  names(tabla) <- columnas_resumen_qc_dnmtools[-4L]
  tabla$pct_CpGx <- 100 * tabla$n_CpGx / (tabla$n_CpG + tabla$n_CpGx)
  tabla <- tabla[columnas_resumen_qc_dnmtools]
  temporal <- tempfile("summary_qc_dnmtools_", tmpdir = dirname(salida),
                       fileext = ".tsv")
  on.exit(unlink(temporal), add = TRUE)
  write.table(tabla, temporal, sep = "\t", quote = FALSE, row.names = FALSE,
              na = "NA", fileEncoding = "UTF-8")
  if (!file.copy(temporal, salida, overwrite = TRUE)) {
    stop("No se pudo guardar el resumen: ", salida, call. = FALSE)
  }
  message("TSV resumidos: ", length(archivos), " -> ", salida)
  invisible(tabla)
}

ejecutar_resumen_qc_dnmtools <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) != 2L) {
    stop("Uso: Rscript --vanilla scripts/summarize_qc_dnmtools.R carpeta_resultados salida.tsv",
         call. = FALSE)
  }
  resumir_qc_dnmtools(args[[1L]], args[[2L]])
}

if (sys.nframe() == 0L) ejecutar_resumen_qc_dnmtools()
