#!/usr/bin/env Rscript
# Desde la raiz: Rscript --vanilla scripts/11_test_qc_dnmtools.R
source("scripts/qc_dnmtools.R")

probar_qc_dnmtools <- function() {
  carpeta <- tempfile("qc_dnmtools_test_")
  dir.create(carpeta)
  salida <- file.path(carpeta, "qc.tsv")
  extra <- file.path(carpeta, "extra.meth.gz")
  on.exit({
    unlink(c(salida, extra))
    unlink(carpeta, recursive = FALSE)
  }, add = TRUE)
  ruta <- "tests/fixtures/dnmtools_1.5.1.meth.gz"
  # A mano: CHH=[8], CpG=[10,12], CpGx=[7,0]. Denominador:
  # todos los registros del contexto, incluidos los de cobertura cero.
  esperado <- data.frame(
    context = c("CHH", "CpG", "CpGx"), n_records = c(1, 2, 2),
    n_zero_coverage = c(0, 0, 1), median_coverage = c(8, 11, 3.5),
    pct_coverage_ge5 = c(100, 100, 50), pct_coverage_ge10 = c(0, 100, 0),
    pct_coverage_ge20 = c(0, 0, 0), stringsAsFactors = FALSE
  )
  # Dos cabeceras + cinco datos: bloques solo de comentarios, contextos
  # repartidos entre bloques y ultimo bloque incompleto.
  for (tamano in c(1, 2, 3, 100)) {
    obtenido <- qc_meth_dnmtools(ruta, salida, tamano_bloque = tamano)
    stopifnot(identical(obtenido, esperado),
              identical(verificar_qc_dnmtools(salida), esperado))
  }
  # La mediana pondera las frecuencias, no los bins ni las medianas de bloques.
  stopifnot(mediana_frecuencias_cobertura(c(0, 5, 20), c(1, 3, 1)) == 5)
  escribir_gzip <- function(lineas) {
    conexion <- gzfile(extra, "wt")
    writeLines(lineas, conexion)
    close(conexion)
  }
  # Complemento: umbrales inclusivos, 20 positivo y mediana impar.
  escribir_gzip(c("# limites", paste("chr1", 0:6, "+", "CpG",
                                     "0.5", c(0, 4, 5, 9, 10, 19, 20), sep = "\t")))
  limites <- qc_meth_dnmtools(extra, salida, tamano_bloque = 2)
  stopifnot(limites$n_records == 7, limites$n_zero_coverage == 1,
            limites$median_coverage == 9,
            isTRUE(all.equal(unname(unlist(limites[5:7])), 100 * c(5, 3, 1) / 7)))

  # Prueba del comando real y su modo de verificacion, no solo de la funcion.
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  ejecutar <- function(argumentos) {
    registro <- suppressWarnings(system2(rscript, shQuote(c("--vanilla",
      "scripts/run_qc_dnmtools.R", argumentos)), stdout = TRUE, stderr = TRUE))
    list(registro = registro, estado = if (is.null(attr(registro, "status"))) 0L else attr(registro, "status"))
  }
  comando <- ejecutar(c(ruta, salida, "2"))
  stopifnot(comando$estado == 0L, identical(verificar_qc_dnmtools(salida), esperado),
            ejecutar(c("--verificar", salida))$estado == 0L)

  # Error en un bloque posterior: codigo no cero, ruta y error en el log,
  # sin publicar un TSV nuevo ni reemplazar el anterior.
  escribir_gzip(c("# cabecera", "chr1 0 + CpG 0.5 10", "chr1 1 + CpG 0.5 -1"))
  fallo <- ejecutar(c(extra, salida, "2"))
  stopifnot(fallo$estado != 0L,
            any(grepl(extra, fallo$registro, fixed = TRUE)),
            any(grepl("Bloque 2", fallo$registro, fixed = TRUE)),
            identical(verificar_qc_dnmtools(salida), esperado))
  escribir_gzip(c("# solo cabecera", "# sin registros"))
  unlink(salida)
  stopifnot(ejecutar(c(extra, salida, "1"))$estado != 0L, !file.exists(salida))
  writeLines("context\tn_records\nCpG\t1", salida)
  stopifnot(ejecutar(c("--verificar", salida))$estado != 0L)

  for (tamano in list(0, -1, 1.5, Inf, NA_real_)) {
    error <- tryCatch(qc_meth_dnmtools(ruta, salida, tamano), error = identity)
    stopifnot(inherits(error, "error"))
  }
  print(esperado, row.names = FALSE)
  message("OK: varios bloques, contextos distintos, frecuencias, mediana exacta, ceros, umbrales, comando, TSV y errores.")
  invisible(esperado)
}

if (sys.nframe() == 0L) probar_qc_dnmtools()
