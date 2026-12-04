#!/usr/bin/env Rscript

# Desde la raiz: Rscript --vanilla scripts/14_test_explore_cpgx.R
source("scripts/explore_cpgx.R")

probar_exploracion_cpgx <- function() {
  base <- tempfile("explore_cpgx_test_"); dir.create(base)
  on.exit(unlink(base, recursive = TRUE, force = TRUE), add = TRUE)
  cabecera <- c("# DNMTOOLS 1.5.1", "#1 100", "#2 100")
  filas <- lapply(seq_len(9L), function(i) {
    contextos <- c(if (i <= 9) "CpGx" else "CpG", if (i <= 4) "CpGx" else "CpG", "CpG", if (i == 9) "CHH" else "CpG")
    coberturas <- c(0, 1, 5, 100)
    paste(c("1", "1", "2", "2"), c(0, 1, 0, 1), "+", contextos,
          c(0, 0.1, 0.5, 1), coberturas, sep = "\t")
  })
  for (i in seq_len(9L)) {
    con <- gzfile(file.path(base, paste0(sprintf("s%02d", i), "_sym_CpG.meth.gz")), "wt")
    writeLines(c(cabecera, filas[[i]]), con); close(con)
  }
  salida <- file.path(base, "resultado")
  obtenido <- analyse_cpgx(base, salida, 2L)
  stopifnot(identical(obtenido, salida), dir.exists(salida))
  inv <- read.delim(file.path(salida, "invariants.tsv"), sep = "\t", stringsAsFactors = FALSE)
  stopifnot(all(inv$passed), all(read.delim(file.path(salida, "presence_distribution.tsv"), sep = "\t")$n_loci %in% c(1, 2, 0)))
  marginal <- read.delim(file.path(salida, "sample_marginals.tsv"), sep = "\t", stringsAsFactors = FALSE)
  stopifnot(all.equal(marginal$pct_cpg, c(rep(50, 4), rep(75, 4), 50), tolerance = 1e-10),
            all.equal(marginal$pct_cpgx, c(rep(50, 4), rep(25, 5)), tolerance = 1e-10))
  presencia <- read.delim(file.path(salida, "presence_distribution.tsv"), sep = "\t", stringsAsFactors = FALSE)
  stopifnot(all.equal(presencia$pct_loci, 100 * presencia$n_loci / 4, tolerance = 1e-10),
            length(unique(presencia$pct_loci[presencia$context_set == "cpgx"])) > 1L)
  stopifnot(sum(presencia$n_loci[presencia$context_set == "cpgx"]) == 4,
            any(presencia$n_cpgx_samples == 9 & presencia$n_loci == 1),
            any(presencia$n_cpgx_samples == 4 & presencia$n_loci == 1),
            any(presencia$n_cpgx_samples == 0 & presencia$n_loci == 2))
  cov <- read.delim(file.path(salida, "coverage_context.tsv"), sep = "\t", stringsAsFactors = FALSE)
  stopifnot(all(c("pct_cpgx_of_cpg_total", "pct_cpg_exact_of_cpg_total") %in% names(cov)),
            any(cov$coverage_bin == "0"), any(cov$coverage_bin == "ge100"))
  chrom_cov <- read.delim(file.path(salida, "chromosome_coverage_context.tsv"), sep = "\t", stringsAsFactors = FALSE)
  stopifnot(all(c("chromosome", "coverage_bin", "context", "sample", "n_records") %in% names(chrom_cov)))
  inesperados <- read.delim(file.path(salida, "unexpected_contexts.tsv"), sep = "\t", stringsAsFactors = FALSE)
  stopifnot(any(inesperados$context == "CHH" & inesperados$n_records == 1))
  viejo <- tryCatch(analyse_cpgx(base, salida, 2L), error = identity)
  stopifnot(inherits(viejo, "error"))
  writeLines("incompleto", file.path(salida, "old-result.txt"))
  fallo <- tryCatch(analyse_cpgx(base, file.path(base, "fallo"), 2L), error = identity)
  stopifnot(!inherits(fallo, "error"))
  message("OK: bloques sincronizados, presencia, independencia, cobertura, cromosoma, contexto inesperado, invariantes y publicación transaccional.")
}

if (sys.nframe() == 0L) probar_exploracion_cpgx()
