#!/usr/bin/env Rscript
# Desde la raiz; solo R base, sin renv ni paquetes adicionales.
source("scripts/qc_dnmtools.R")

run_qc_dnmtools <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (length(args) == 2L && args[[1L]] == "--verificar") {
    verificar_qc_dnmtools(args[[2L]])
    message("OK: TSV QC verificado: ", args[[2L]])
    return(invisible(NULL))
  }
  if (!length(args) %in% c(2L, 3L)) {
    stop("Uso: Rscript --vanilla scripts/run_qc_dnmtools.R entrada.meth.gz salida.tsv [lineas_por_bloque]",
         call. = FALSE)
  }
  tryCatch(
    qc_meth_dnmtools(args[[1L]], args[[2L]],
                     if (length(args) == 3L) suppressWarnings(as.numeric(args[[3L]])) else 100000L),
    error = function(e) stop("Archivo ", args[[1L]], ": ", conditionMessage(e), call. = FALSE)
  )
}

if (sys.nframe() == 0L) run_qc_dnmtools()
