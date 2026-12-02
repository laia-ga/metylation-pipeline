# Solo R base. Ejecutar desde la raiz del proyecto.
source("scripts/read_dnmtools.R")

# Histograma disperso: memoria proporcional a las coberturas distintas,
# nunca a la cobertura maxima ni al numero total de registros.
mediana_frecuencias_cobertura <- function(coberturas, frecuencias) {
  orden <- order(coberturas)
  coberturas <- coberturas[orden]
  acumuladas <- cumsum(frecuencias[orden])
  n <- sum(frecuencias)
  rangos <- c(floor((n + 1) / 2), floor(n / 2) + 1)
  mean(vapply(rangos, function(rango) {
    coberturas[which(acumuladas >= rango)[[1L]]]
  }, numeric(1)))
}

columnas_qc_dnmtools <- c("context", "n_records", "n_zero_coverage",
                          "median_coverage", "pct_coverage_ge5",
                          "pct_coverage_ge10", "pct_coverage_ge20")

# Se usa tambien en Slurm para comprobar el TSV antes de seguir.
verificar_qc_dnmtools <- function(ruta) {
  tabla <- read.delim(ruta, header = TRUE, sep = "\t", quote = "",
                      comment.char = "", check.names = FALSE,
                      colClasses = c("character", rep("numeric", 6)),
                      stringsAsFactors = FALSE)
  if (!identical(names(tabla), columnas_qc_dnmtools) || nrow(tabla) == 0L ||
      anyNA(tabla) || any(!nzchar(tabla$context)) || anyDuplicated(tabla$context)) {
    stop("TSV QC vacio, contextos repetidos o columnas invalidas: ", ruta,
         call. = FALSE)
  }
  numeros <- as.matrix(tabla[-1L])
  if (any(!is.finite(numeros)) || any(numeros < 0) ||
      any(tabla$n_records < 1 | tabla$n_records != floor(tabla$n_records)) ||
      any(tabla$n_zero_coverage != floor(tabla$n_zero_coverage)) ||
      any(tabla$n_zero_coverage > tabla$n_records) ||
      any(tabla$pct_coverage_ge5 > 100) ||
      any(tabla$pct_coverage_ge10 > tabla$pct_coverage_ge5) ||
      any(tabla$pct_coverage_ge20 > tabla$pct_coverage_ge10)) {
    stop("Metricas invalidas en TSV QC: ", ruta, call. = FALSE)
  }
  tabla
}

qc_meth_dnmtools <- function(ruta, salida, tamano_bloque = 100000L) {
  if (!is.character(ruta) || length(ruta) != 1L || is.na(ruta) ||
      !file.exists(ruta) || dir.exists(ruta)) {
    stop("Archivo de entrada inexistente: ", ruta, call. = FALSE)
  }
  if (!is.numeric(tamano_bloque) || length(tamano_bloque) != 1L ||
      is.na(tamano_bloque) || !is.finite(tamano_bloque) || tamano_bloque < 1 ||
      tamano_bloque != floor(tamano_bloque) || tamano_bloque > .Machine$integer.max) {
    stop("tamano_bloque debe ser un entero positivo.", call. = FALSE)
  }
  if (!is.character(salida) || length(salida) != 1L || is.na(salida) ||
      !nzchar(salida) || !dir.exists(dirname(salida)) || dir.exists(salida)) {
    stop("La salida debe estar en una carpeta existente.", call. = FALSE)
  }
  if (normalizePath(ruta, winslash = "/") ==
      normalizePath(salida, winslash = "/", mustWork = FALSE)) {
    stop("La salida no puede sobrescribir la entrada.", call. = FALSE)
  }
  conexion <- gzfile(ruta, "rt")
  on.exit(close(conexion), add = TRUE)
  histogramas <- list()
  bloque <- 0
  repeat {
    # Bloques de lineas fisicas: tambien funcionan con bloques solo de cabeceras.
    lineas <- withCallingHandlers(
      readLines(conexion, n = as.integer(tamano_bloque)),
      warning = function(w) stop(conditionMessage(w), call. = FALSE)
    )
    if (!length(lineas)) break
    bloque <- bloque + 1
    lineas <- lineas[nzchar(trimws(sub("#.*$", "", lineas)))]
    if (!length(lineas)) next
    texto <- textConnection(lineas)
    datos <- tryCatch(
      leer_tabla_meth_dnmtools(texto),
      error = function(e) stop("Bloque ", bloque, ": ", conditionMessage(e), call. = FALSE),
      finally = close(texto)
    )
    for (contexto in unique(datos$context)) {
      coberturas <- datos$coverage[datos$context == contexto]
      frecuencias <- table(coberturas)
      previo <- histogramas[[contexto]]
      claves <- union(names(previo), names(frecuencias))
      combinado <- setNames(numeric(length(claves)), claves)
      combinado[names(previo)] <- previo
      combinado[names(frecuencias)] <- combinado[names(frecuencias)] +
        as.numeric(frecuencias)
      histogramas[[contexto]] <- combinado
    }
  }
  if (!length(histogramas)) stop("El archivo no contiene registros .meth.", call. = FALSE)
  filas <- lapply(sort(names(histogramas)), function(contexto) {
    frecuencias <- histogramas[[contexto]]
    coberturas <- as.numeric(names(frecuencias))
    n <- sum(frecuencias)
    porcentajes <- vapply(c(5, 10, 20), function(umbral) {
      100 * sum(frecuencias[coberturas >= umbral]) / n
    }, numeric(1))
    data.frame(context = contexto, n_records = n,
               n_zero_coverage = sum(frecuencias[coberturas == 0]),
               median_coverage = mediana_frecuencias_cobertura(coberturas, frecuencias),
               pct_coverage_ge5 = porcentajes[[1L]],
               pct_coverage_ge10 = porcentajes[[2L]],
               pct_coverage_ge20 = porcentajes[[3L]], stringsAsFactors = FALSE)
  })
  tabla <- do.call(rbind, filas)
  temporal <- tempfile("qc_dnmtools_", tmpdir = dirname(salida), fileext = ".tsv")
  on.exit(unlink(temporal), add = TRUE)
  write.table(tabla, temporal, sep = "\t", quote = FALSE, row.names = FALSE,
              fileEncoding = "UTF-8")
  releida <- verificar_qc_dnmtools(temporal)
  if (!isTRUE(all.equal(tabla, releida))) stop("Fallo al releer el TSV QC.", call. = FALSE)
  if (!file.copy(temporal, salida, overwrite = TRUE)) {
    stop("No se pudo guardar el TSV: ", salida, call. = FALSE)
  }
  if (!isTRUE(all.equal(tabla, verificar_qc_dnmtools(salida)))) {
    stop("El TSV guardado no coincide con el QC calculado.", call. = FALSE)
  }
  message("OK: ", ruta, " -> ", salida, " (", sum(tabla$n_records),
          " registros, ", nrow(tabla), " contextos, ", bloque, " bloques).")
  invisible(tabla)
}
