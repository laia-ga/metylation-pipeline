# Lector del formato .meth.gz de DNMTools 1.5.1, con seis columnas sin nombres.
# Ejecutar source() desde la raiz del repositorio. Solo requiere R base.
# Interpretacion compartida por el lector de inspeccion y el QC por bloques.
leer_tabla_meth_dnmtools <- function(conexion, n_filas = -1L) {
  datos <- read.table(
    conexion, header = FALSE, sep = "", comment.char = "#", quote = "",
    col.names = c("chr", "position0", "strand", "context",
                  "methylation_fraction", "coverage"), row.names = NULL,
    colClasses = c("character", "numeric", "character", "character",
                   "numeric", "numeric"), nrows = n_filas,
    fill = FALSE, stringsAsFactors = FALSE, check.names = FALSE
  )
  if (ncol(datos) != 6L) {
    stop("El formato .meth requiere exactamente seis columnas.", call. = FALSE)
  }
  if (anyNA(datos) || any(!is.finite(datos$position0)) ||
      any(datos$position0 < 0 | datos$position0 != floor(datos$position0)) ||
      any(!datos$strand %in% c("+", "-")) ||
      any(!is.finite(datos$methylation_fraction)) ||
      any(datos$methylation_fraction < 0 | datos$methylation_fraction > 1) ||
      any(!is.finite(datos$coverage)) ||
      any(datos$coverage < 0 | datos$coverage != floor(datos$coverage))) {
    stop("Valores invalidos en el archivo .meth.", call. = FALSE)
  }
  datos
}

leer_meth_dnmtools <- function(ruta, n_filas = Inf, posicion_base1 = FALSE) {
  if (!is.character(ruta) || length(ruta) != 1L || is.na(ruta) ||
      !file.exists(ruta) || dir.exists(ruta)) {
    stop("Indica un archivo .meth.gz existente.", call. = FALSE)
  }
  if (!is.numeric(n_filas) || length(n_filas) != 1L || is.na(n_filas) ||
      n_filas < 0 || (is.finite(n_filas) &&
      (n_filas != floor(n_filas) || n_filas > .Machine$integer.max))) {
    stop("n_filas debe ser un entero no negativo o Inf.", call. = FALSE)
  }
  if (!is.logical(posicion_base1) || length(posicion_base1) != 1L ||
      is.na(posicion_base1)) {
    stop("posicion_base1 debe ser TRUE o FALSE.", call. = FALSE)
  }

  datos <- data.frame(chr = character(), position0 = numeric(),
                      strand = character(), context = character(),
                      methylation_fraction = numeric(), coverage = numeric(),
                      stringsAsFactors = FALSE)
  conexion <- gzfile(ruta, open = "rt")
  on.exit(close(conexion), add = TRUE)
  if (n_filas != 0) {
    datos <- leer_tabla_meth_dnmtools(
      conexion, if (is.infinite(n_filas)) -1L else as.integer(n_filas)
    )
  }
  # No se fusionan hebras, no se normaliza CpGx ni se reconstruyen conteos.
  if (posicion_base1) datos$position <- datos$position0 + 1
  datos
}
