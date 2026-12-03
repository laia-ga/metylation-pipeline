#!/usr/bin/env Rscript
# Desde la raiz; solo R base, sin renv ni paquetes adicionales.
source("scripts/read_dnmtools.R")

columnas_validacion_dnmtools <- c(
  "file", "n_records", "chromosome_headers_identical",
  "coordinates_identical", "duplicate_coordinates", "positions_ordered",
  "positions_in_bounds", "all_positive_strand", "overall_ok", "error"
)

leer_cabeceras_cromosomicas <- function(lineas, ruta) {
  cabeceras <- lineas[grepl("^\\s*#", lineas)]
  longitudes <- numeric()
  for (linea in cabeceras) {
    tokens <- strsplit(sub("^\\s*#\\s*", "", linea), "[[:space:]]+")[[1L]]
    tokens <- tokens[nzchar(tokens)]
    if (length(tokens) < 2L) next
    for (i in seq_len(length(tokens) - 1L)) {
      cromosoma <- tokens[[i]]
      longitud <- suppressWarnings(as.numeric(tokens[[i + 1L]]))
      if (grepl("^chr[[:alnum:]_.-]+$", cromosoma, ignore.case = TRUE) &&
          is.finite(longitud) && longitud > 0 && longitud == floor(longitud)) {
        if (cromosoma %in% names(longitudes)) {
          stop("Longitud cromosomica repetida en ", ruta, ": ", cromosoma,
               call. = FALSE)
        }
        longitudes[[cromosoma]] <- longitud
        break
      }
    }
  }
  if (!length(longitudes)) {
    stop("No se encontraron longitudes cromosomicas en la cabecera: ", ruta,
         call. = FALSE)
  }
  longitudes
}

abrir_validador_dnmtools <- function(ruta, tamano_bloque) {
  conexion <- gzfile(ruta, "rt")
  estado <- new.env(parent = emptyenv())
  estado$ruta <- ruta
  estado$conexion <- conexion
  estado$tamano_bloque <- tamano_bloque
  estado$lineas_cabecera <- character()
  estado$datos_leidos <- FALSE
  estado$fin <- FALSE
  estado$n_records <- 0L
  estado$ultimo_chr <- NA_character_
  estado$ultima_posicion <- NA_real_
  estado$hebras_posicion <- character()
  estado$ordenado <- TRUE
  estado$duplicado <- FALSE
  estado$en_rango <- TRUE
  estado$hebra_positiva <- TRUE
  estado$error <- NA_character_
  estado
}

cerrar_validador_dnmtools <- function(estado) close(estado$conexion)

leer_bloque_validador_dnmtools <- function(estado) {
  if (estado$fin) return(NULL)
  datos_lineas <- character()
  repeat {
    lineas <- withCallingHandlers(
      readLines(estado$conexion, n = estado$tamano_bloque),
      warning = function(w) stop(conditionMessage(w), call. = FALSE)
    )
    if (!length(lineas)) {
      estado$fin <- TRUE
      break
    }
    comentarios <- grepl("^\\s*#", lineas) | !nzchar(trimws(lineas))
    estado$lineas_cabecera <- c(estado$lineas_cabecera, lineas[comentarios])
    datos_lineas <- c(datos_lineas, lineas[!comentarios])
    if (length(datos_lineas) >= estado$tamano_bloque) break
  }
  if (!length(datos_lineas)) return(NULL)
  texto <- textConnection(datos_lineas)
  on.exit(close(texto), add = TRUE)
  datos <- leer_tabla_meth_dnmtools(texto)
  if (!estado$datos_leidos) {
    estado$cromosomas <- leer_cabeceras_cromosomicas(estado$lineas_cabecera,
                                                     estado$ruta)
    estado$datos_leidos <- TRUE
  }
  datos
}

actualizar_estado_dnmtools <- function(estado, datos) {
  for (i in seq_len(nrow(datos))) {
    cromosoma <- datos$chr[[i]]
    posicion <- datos$position0[[i]]
    hebra <- datos$strand[[i]]
    if (!is.na(estado$ultimo_chr) && cromosoma < estado$ultimo_chr) {
      estado$ordenado <- FALSE
    }
    if (!is.na(estado$ultimo_chr) && cromosoma == estado$ultimo_chr &&
        posicion < estado$ultima_posicion) {
      estado$ordenado <- FALSE
    }
    if (is.na(estado$ultimo_chr) || cromosoma != estado$ultimo_chr ||
        posicion != estado$ultima_posicion) {
      estado$hebras_posicion <- character()
    }
    if (hebra %in% estado$hebras_posicion) estado$duplicado <- TRUE
    estado$hebras_posicion <- c(estado$hebras_posicion, hebra)
    if (hebra != "+") estado$hebra_positiva <- FALSE
    if (!(cromosoma %in% names(estado$cromosomas)) ||
        posicion < 0 || posicion >= estado$cromosomas[[cromosoma]]) {
      estado$en_rango <- FALSE
    }
    estado$ultimo_chr <- cromosoma
    estado$ultima_posicion <- posicion
    estado$n_records <- estado$n_records + 1L
  }
}

validar_dnmtools <- function(carpeta, salida, tamano_bloque = 100000L) {
  if (!dir.exists(carpeta)) stop("La carpeta no existe: ", carpeta, call. = FALSE)
  if (dir.exists(salida) || !dir.exists(dirname(salida))) {
    stop("La salida debe ser un archivo en una carpeta existente.", call. = FALSE)
  }
  if (!is.numeric(tamano_bloque) || length(tamano_bloque) != 1L ||
      !is.finite(tamano_bloque) || tamano_bloque < 1 ||
      tamano_bloque != floor(tamano_bloque)) {
    stop("tamano_bloque debe ser un entero positivo.", call. = FALSE)
  }
  archivos <- sort(list.files(carpeta, pattern = "_sym_CpG\\.meth\\.gz$",
                              full.names = TRUE, recursive = FALSE))
  if (!length(archivos)) stop("No hay archivos *_sym_CpG.meth.gz.", call. = FALSE)
  estados <- lapply(archivos, abrir_validador_dnmtools, as.integer(tamano_bloque))
  on.exit(lapply(estados, cerrar_validador_dnmtools), add = TRUE)
  referencia_cabeceras <- NULL
  coordenadas_iguales <- TRUE
  bloque <- 0L
  repeat {
    bloques <- lapply(estados, leer_bloque_validador_dnmtools)
    presentes <- vapply(bloques, Negate(is.null), logical(1))
    if (!any(presentes)) break
    bloque <- bloque + 1L
    if (any(presentes) && !all(presentes)) {
      coordenadas_iguales <- FALSE
      for (i in which(!presentes)) estados[[i]]$error <-
        paste0("archivo termina antes que la referencia en el bloque ", bloque)
      for (i in which(presentes)) estados[[i]]$error <-
        paste0("archivo contiene registros despues del final de otro en el bloque ", bloque)
    }
    for (i in seq_along(estados)) {
      if (is.null(bloques[[i]])) next
      actualizar_estado_dnmtools(estados[[i]], bloques[[i]])
    }
    if (all(presentes)) {
      claves <- lapply(bloques, function(datos) paste(datos$chr, datos$position0,
                                                      datos$strand, sep = "\t"))
      if (!all(vapply(claves[-1L], identical, logical(1), claves[[1L]]))) {
        coordenadas_iguales <- FALSE
        for (i in seq_along(estados)) if (is.na(estados[[i]]$error))
          estados[[i]]$error <- paste0("coordenadas distintas en el bloque ", bloque)
      }
    }
  }
  if (is.null(referencia_cabeceras)) referencia_cabeceras <- estados[[1L]]$cromosomas
  cabeceras_iguales <- vapply(estados, function(estado)
    identical(estado$cromosomas, referencia_cabeceras), logical(1))
  filas <- lapply(seq_along(estados), function(i) {
    estado <- estados[[i]]
    cabecera_ok <- cabeceras_iguales[[i]]
    coord_ok <- coordenadas_iguales
    error <- estado$error
    if (!cabecera_ok && is.na(error)) error <- "cabeceras cromosomicas distintas"
    checks <- c(cabecera_ok, coord_ok, !estado$duplicado, estado$ordenado,
                estado$en_rango, estado$hebra_positiva)
    data.frame(file = basename(archivos[[i]]), n_records = estado$n_records,
               chromosome_headers_identical = cabecera_ok,
               coordinates_identical = coord_ok,
               duplicate_coordinates = estado$duplicado,
               positions_ordered = estado$ordenado,
               positions_in_bounds = estado$en_rango,
               all_positive_strand = estado$hebra_positiva,
               overall_ok = all(checks), error = ifelse(is.na(error), "", error),
               stringsAsFactors = FALSE)
  })
  tabla <- do.call(rbind, filas)
  write.table(tabla, salida, sep = "\t", quote = FALSE, row.names = FALSE,
              na = "NA", fileEncoding = "UTF-8")
  message("Validacion DNMTools: ", nrow(tabla), " archivo(s), registros por archivo: ",
          paste(unique(tabla$n_records), collapse = ", "), " -> ", salida)
  if (!all(tabla$overall_ok)) stop("La validacion DNMTools encontro fallos; revise: ", salida,
                                  call. = FALSE)
  invisible(tabla)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L && length(args) != 3L) {
    stop("Uso: Rscript --vanilla scripts/validate_dnmtools.R carpeta salida.tsv [lineas_por_bloque]",
         call. = FALSE)
  }
  validar_dnmtools(args[[1L]], args[[2L]],
                   if (length(args) == 3L) as.numeric(args[[3L]]) else 100000L)
}
