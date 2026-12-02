#!/usr/bin/env Rscript

# Desde la raiz: Rscript --vanilla scripts/10_test_dnmtools.R
source("scripts/read_dnmtools.R")

probar_dnmtools <- function() {
  ruta <- "tests/fixtures/dnmtools_1.5.1.meth.gz"
  # Verifica que el fixture es realmente gzip y contiene cabeceras comentadas.
  stopifnot(identical(readBin(ruta, "raw", n = 2L), as.raw(c(31, 139))))
  conexion <- gzfile(ruta, "rt")
  lineas <- readLines(conexion)
  close(conexion)
  stopifnot(sum(startsWith(lineas, "#")) == 2L)

  esperado <- data.frame(
    chr = c("chr1", "chr1", "chr1", "chr2", "chr2"),
    position0 = c(0, 99, 100, 199, 299),
    strand = c("+", "-", "+", "-", "+"),
    context = c("CpG", "CpGx", "CHH", "CpG", "CpGx"),
    methylation_fraction = c(0, 0.333333, 0.125, 1, 0),
    coverage = c(10, 7, 8, 12, 0), stringsAsFactors = FALSE
  )
  datos <- leer_meth_dnmtools(ruta)
  stopifnot(identical(datos, esperado))
  # La fraccion 0.333333 con cobertura 7 no debe redondearse a conteos.
  stopifnot(identical(leer_meth_dnmtools(ruta, n_filas = 2), esperado[1:2, ]),
            identical(leer_meth_dnmtools(ruta, n_filas = 1), esperado[1, ]),
            identical(leer_meth_dnmtools(ruta, n_filas = 100), esperado),
            identical(leer_meth_dnmtools(ruta, n_filas = 0), esperado[FALSE, ]))

  regional <- leer_meth_dnmtools(ruta, posicion_base1 = TRUE)
  stopifnot(identical(regional[names(esperado)], esperado),
            identical(regional$position, c(1, 100, 101, 200, 300)),
            identical(regional$position, regional$position0 + 1))
  # Una region inclusiva chr1:100-100 selecciona la posicion original 99.
  incluido <- regional$chr == "chr1" & regional$position >= 100 &
    regional$position <= 100
  stopifnot(identical(which(incluido), 2L))

  for (limite in list(-1, 1.5, NA_real_, -Inf, c(1, 2), "2")) {
    error <- tryCatch(leer_meth_dnmtools(ruta, n_filas = limite), error = identity)
    stopifnot(inherits(error, "error"))
  }
  print(regional, row.names = FALSE)
  message("OK: gzip, cabeceras #, seis columnas, CpG/CpGx, fraccion y cobertura originales, limite de filas y base 1 = base 0 + 1.")
  invisible(regional)
}

if (sys.nframe() == 0L) probar_dnmtools()
