#!/usr/bin/env Rscript
# Desde la raiz: Rscript --vanilla scripts/13_test_validate_dnmtools.R
source("scripts/validate_dnmtools.R")

probar_validacion_dnmtools <- function() {
  base <- tempfile("validate_dnmtools_test_"); dir.create(base)
  on.exit(unlink(base, recursive = TRUE), add = TRUE)
  cabecera <- c("# DNMTools 1.5.1 synthetic", "# chr1 100", "# chr2 200")
  filas <- c("chr1\t0\t+\tCpG\t0.5\t10", "chr1\t5\t+\tCpGx\t0.2\t8",
             "chr2\t10\t+\tCpG\t0.8\t12")
  escribir <- function(nombre, contenido) {
    con <- gzfile(file.path(base, nombre), "wt"); writeLines(contenido, con); close(con)
  }
  escribir("a_sym_CpG.meth.gz", c(cabecera, filas))
  escribir("b_sym_CpG.meth.gz", c(cabecera, sub("CpGx", "CpG", filas)))
  salida <- file.path(base, "ok.tsv")
  stopifnot(isTRUE(all(validar_dnmtools(base, salida, 2L)$overall_ok)))
  escribir("b_sym_CpG.meth.gz", c(cabecera, filas[1], filas[3], filas[2]))
  fallo <- tryCatch(validar_dnmtools(base, file.path(base, "order.tsv"), 2L), error = identity)
  stopifnot(inherits(fallo, "error"))
  escribir("b_sym_CpG.meth.gz", c(cabecera, filas[1], "chr1\t6\t+\tCpG\t0.2\t8", filas[3]))
  fallo <- tryCatch(validar_dnmtools(base, file.path(base, "coordinate.tsv"), 2L), error = identity)
  stopifnot(inherits(fallo, "error"))
  escribir("b_sym_CpG.meth.gz", c(cabecera, filas[1], filas[2], filas[2], filas[3]))
  fallo <- tryCatch(validar_dnmtools(base, file.path(base, "bad.tsv"), 2L), error = identity)
  stopifnot(inherits(fallo, "error"), file.exists(file.path(base, "bad.tsv")))
  escribir("b_sym_CpG.meth.gz", c(cabecera, filas[1], "chr1\t5\t-\tCpG\t0.2\t8", filas[3]))
  fallo <- tryCatch(validar_dnmtools(base, file.path(base, "strand.tsv"), 2L), error = identity)
  stopifnot(inherits(fallo, "error"))
  escribir("b_sym_CpG.meth.gz", c(cabecera, filas[1], "chr1\t105\t+\tCpG\t0.2\t8", filas[3]))
  fallo <- tryCatch(validar_dnmtools(base, file.path(base, "bounds.tsv"), 2L), error = identity)
  stopifnot(inherits(fallo, "error"))
  escribir("b_sym_CpG.meth.gz", c("# DNMTools 1.5.1 synthetic", "# chr1 101", "# chr2 200", filas))
  fallo <- tryCatch(validar_dnmtools(base, file.path(base, "headers.tsv"), 2L), error = identity)
  stopifnot(inherits(fallo, "error"))
  message("OK: validacion positiva y fallos de coordenadas, orden, duplicados, hebra, limites y cabeceras.")
}

if (sys.nframe() == 0L) probar_validacion_dnmtools()
