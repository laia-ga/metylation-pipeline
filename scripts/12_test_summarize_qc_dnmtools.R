#!/usr/bin/env Rscript
# Desde la raiz: Rscript --vanilla scripts/12_test_summarize_qc_dnmtools.R
source("scripts/summarize_qc_dnmtools.R")

probar_resumen_qc_dnmtools <- function() {
  carpeta <- tempfile("summarize_qc_dnmtools_test_")
  dir.create(carpeta)
  on.exit(unlink(carpeta, recursive = TRUE), add = TRUE)
  escribir <- function(nombre, contenido) writeLines(contenido, file.path(carpeta, nombre))
  cabecera <- paste(c("context", "n_records", "n_zero_coverage", "median_coverage",
                      "pct_coverage_ge5", "pct_coverage_ge10", "pct_coverage_ge20"),
                    collapse = "\t")
  escribir("muestra_a.qc.tsv", c(cabecera, "CpG\t4\t1\t7.5\t75\t50\t25"))
  escribir("muestra_b.qc.tsv", c(cabecera, "CpG\t2\t0\t12\t100\t100\t50",
                                "CpGx\t3\t0\t8\t100\t33.3333333333\t0"))
  salida <- file.path(carpeta, "resumen.tsv")
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  registro <- system2(rscript, c("--vanilla", "scripts/summarize_qc_dnmtools.R",
                                 carpeta, salida), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(registro, "status"))) stop(paste(registro, collapse = "\n"))
  stopifnot(file.exists(salida),
            any(grepl("TSV resumidos: 2", registro, fixed = TRUE)))
  obtenido <- read.delim(salida, header = TRUE, sep = "\t", check.names = FALSE,
                         na.strings = "NA", stringsAsFactors = FALSE)
  stopifnot(identical(obtenido$file, c("muestra_a.qc.tsv", "muestra_b.qc.tsv")),
            isTRUE(all.equal(obtenido$n_CpG, c(4, 2))),
            isTRUE(all.equal(obtenido$n_CpGx, c(0, 3))),
            isTRUE(all.equal(obtenido$pct_CpGx, c(0, 60))),
            isTRUE(all.equal(obtenido$CpG_median_coverage, c(7.5, 12))),
            is.na(obtenido$CpGx_median_coverage[[1L]]),
            isTRUE(all.equal(obtenido$CpGx_median_coverage[[2L]], 8)),
            is.na(obtenido$CpGx_pct_coverage_ge5[[1L]]))
  message("OK: dos TSV sinteticos, uno sin CpGx, metricas y recuento resumido.")
  invisible(obtenido)
}

if (sys.nframe() == 0L) probar_resumen_qc_dnmtools()
