#!/usr/bin/env Rscript
# Desde la raiz; solo R base, compatible con R 4.0.4.
source("scripts/read_dnmtools.R")

columnas_validacion_dnmtools <- c(
  "file", "n_records", "chromosome_headers_identical",
  "coordinates_identical", "duplicate_coordinates", "duplicate_check_complete",
  "positions_ordered", "positions_in_bounds", "all_positive_strand",
  "overall_ok", "error", "limitation"
)

leer_cabeceras_cromosomicas <- function(lineas, ruta) {
  longitudes <- numeric()
  for (linea in lineas[grepl("^\\s*#", lineas)]) {
    tokens <- strsplit(sub("^\\s*#\\s*", "", linea), "[[:space:]]+")[[1L]]
    tokens <- tokens[nzchar(tokens)]
    if (length(tokens) < 2L) next
    for (i in seq_len(length(tokens) - 1L)) {
      cromosoma <- tokens[[i]]
      longitud <- suppressWarnings(as.numeric(tokens[[i + 1L]]))
      # DNMTools real usa "#1 longitud"; también se acepta "#chr1 longitud".
      if (nzchar(cromosoma) && !grepl("^[+-]", cromosoma) &&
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
  estado <- new.env(parent = emptyenv())
  estado$ruta <- ruta
  estado$conexion <- gzfile(ruta, "rt")
  estado$tamano_bloque <- tamano_bloque
  estado$lineas_cabecera <- character()
  estado$pendientes <- character()
  estado$datos_leidos <- FALSE
  estado$fin <- FALSE
  estado$fallo_lectura <- FALSE
  estado$n_records <- 0L
  estado$ultimo_rank <- NA_integer_
  estado$ultima_posicion <- NA_real_
  estado$hebras_posicion <- character()
  estado$ordenado <- TRUE
  estado$duplicado <- FALSE
  estado$en_rango <- TRUE
  estado$hebra_positiva <- TRUE
  estado$error <- character()
  estado
}

cerrar_validador_dnmtools <- function(estado) close(estado$conexion)

leer_bloque_validador_dnmtools <- function(estado) {
  if (estado$fin) return(NULL)
  datos_lineas <- estado$pendientes
  estado$pendientes <- character()
  if (length(datos_lineas) >= estado$tamano_bloque) {
    estado$pendientes <- datos_lineas[-seq_len(estado$tamano_bloque)]
    datos_lineas <- datos_lineas[seq_len(estado$tamano_bloque)]
  } else {
    repeat {
      lineas <- withCallingHandlers(
        readLines(estado$conexion, n = estado$tamano_bloque),
        warning = function(w) stop(conditionMessage(w), call. = FALSE)
      )
      if (!length(lineas)) {
        estado$fin <- TRUE
        break
      }
      es_comentario <- grepl("^\\s*#", lineas) | !nzchar(trimws(lineas))
      estado$lineas_cabecera <- c(estado$lineas_cabecera, lineas[es_comentario])
      datos_lineas <- c(datos_lineas, lineas[!es_comentario])
      # El tamaño se cuenta en registros de datos, no en líneas físicas.
      if (length(datos_lineas) >= estado$tamano_bloque) {
        estado$pendientes <- datos_lineas[-seq_len(estado$tamano_bloque)]
        datos_lineas <- datos_lineas[seq_len(estado$tamano_bloque)]
        break
      }
    }
  }
  if (!length(datos_lineas)) {
    if (!estado$datos_leidos) {
      estado$cromosomas <- leer_cabeceras_cromosomicas(estado$lineas_cabecera,
                                                       estado$ruta)
      estado$datos_leidos <- TRUE
      estado$rank_cromosomas <- seq_along(estado$cromosomas)
      names(estado$rank_cromosomas) <- names(estado$cromosomas)
    }
    return(NULL)
  }
  texto <- textConnection(datos_lineas)
  datos <- tryCatch(leer_tabla_meth_dnmtools(texto), finally = close(texto))
  if (!estado$datos_leidos) {
    estado$cromosomas <- leer_cabeceras_cromosomicas(estado$lineas_cabecera,
                                                     estado$ruta)
    estado$datos_leidos <- TRUE
    estado$rank_cromosomas <- seq_along(estado$cromosomas)
    names(estado$rank_cromosomas) <- names(estado$cromosomas)
  }
  datos
}

actualizar_estado_dnmtools <- function(estado, datos) {
  ranks <- unname(estado$rank_cromosomas[datos$chr])
  if (anyNA(ranks)) estado$ordenado <- FALSE
  estado$en_rango <- estado$en_rango && all(!is.na(ranks)) &&
    all(datos$position0 >= 0 & datos$position0 < estado$cromosomas[datos$chr])
  estado$hebra_positiva <- estado$hebra_positiva && all(datos$strand == "+")
  if (length(ranks) > 1L) {
    descenso <- ranks[-1L] < ranks[-length(ranks)] |
      (ranks[-1L] == ranks[-length(ranks)] &
       datos$position0[-1L] < datos$position0[-nrow(datos)])
    estado$ordenado <- estado$ordenado && !any(descenso, na.rm = TRUE)
  }
  if (!is.na(estado$ultimo_rank) && !is.na(ranks[[1L]])) {
    estado$ordenado <- estado$ordenado &&
      !(ranks[[1L]] < estado$ultimo_rank ||
        (ranks[[1L]] == estado$ultimo_rank &&
         datos$position0[[1L]] < estado$ultima_posicion))
  }
  claves <- paste(datos$chr, datos$position0, datos$strand, sep = "\t")
  estado$duplicado <- estado$duplicado || anyDuplicated(claves) > 0L
  if (!is.na(estado$ultimo_rank) && ranks[[1L]] == estado$ultimo_rank &&
      datos$position0[[1L]] == estado$ultima_posicion) {
    estado$duplicado <- estado$duplicado ||
      any(datos$strand[[1L]] %in% estado$hebras_posicion)
  }
  if (length(ranks) > 1L) {
    iguales_ultima <- ranks == ranks[[length(ranks)]] &
      datos$position0 == datos$position0[[length(datos$position0)]]
    estado$hebras_posicion <- unique(datos$strand[iguales_ultima])
  } else {
    estado$hebras_posicion <- unique(c(estado$hebras_posicion, datos$strand))
  }
  estado$ultimo_rank <- ranks[[length(ranks)]]
  estado$ultima_posicion <- datos$position0[[nrow(datos)]]
  estado$n_records <- estado$n_records + nrow(datos)
}

anadir_error <- function(estado, texto) estado$error <- unique(c(estado$error, texto))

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
  coordenadas_iguales <- rep(TRUE, length(estados))
  referencia_disponible <- TRUE
  bloque <- 0L
  repeat {
    bloques <- lapply(estados, function(estado) {
      tryCatch(leer_bloque_validador_dnmtools(estado), error = function(e) {
        estado$fallo_lectura <- TRUE
        estado$fin <- TRUE
        anadir_error(estado, paste0("fallo de lectura: ", conditionMessage(e)))
        NULL
      })
    })
    presentes <- vapply(bloques, Negate(is.null), logical(1))
    if (!any(presentes)) break
    bloque <- bloque + 1L
    if (estados[[1L]]$fallo_lectura) {
      referencia_disponible <- FALSE
      coordenadas_iguales[] <- NA
    } else if (presentes[[1L]]) {
      referencia <- bloques[[1L]]
      clave_ref <- paste(referencia$chr, referencia$position0, referencia$strand, sep = "\t")
      for (i in seq_along(estados)[-1L]) {
        if (!presentes[[i]]) {
          coordenadas_iguales[[i]] <- FALSE
          anadir_error(estados[[i]], paste0("sin bloque equivalente al bloque ", bloque))
        } else if (nrow(bloques[[i]]) != nrow(referencia)) {
          coordenadas_iguales[[i]] <- FALSE
          anadir_error(estados[[i]], paste0("numero de registros distinto en el bloque ", bloque))
        } else {
          clave_i <- paste(bloques[[i]]$chr, bloques[[i]]$position0,
                           bloques[[i]]$strand, sep = "\t")
          if (!identical(clave_ref, clave_i)) {
            coordenadas_iguales[[i]] <- FALSE
            anadir_error(estados[[i]], paste0("coordenadas distintas en el bloque ", bloque))
          }
        }
      }
    } else {
      for (i in seq_along(estados)[-1L]) if (presentes[[i]]) {
        coordenadas_iguales[[i]] <- FALSE
        anadir_error(estados[[i]], paste0("registros adicionales tras el bloque ", bloque - 1L))
      }
    }
    for (i in which(presentes)) actualizar_estado_dnmtools(estados[[i]], bloques[[i]])
    if (any(presentes) && !all(presentes)) {
      for (i in which(!presentes & !vapply(estados, function(x) x$fallo_lectura, logical(1)))) {
        coordenadas_iguales[[i]] <- FALSE
        anadir_error(estados[[i]], paste0("numero total de registros distinto tras el bloque ", bloque))
      }
    }
  }
  if (!referencia_disponible) coordenadas_iguales[] <- NA
  if (is.null(estados[[1L]]$cromosomas)) {
    cabeceras_iguales <- rep(NA, length(estados))
  } else {
    referencia_cabeceras <- estados[[1L]]$cromosomas
    cabeceras_iguales <- vapply(estados, function(estado)
      if (is.null(estado$cromosomas)) NA else identical(estado$cromosomas, referencia_cabeceras),
      logical(1))
  }
  filas <- lapply(seq_along(estados), function(i) {
    estado <- estados[[i]]
    incompleta <- estado$fallo_lectura || !estado$ordenado
    duplicado <- if (incompleta) NA else estado$duplicado
    completa <- !incompleta
    if (!isTRUE(cabeceras_iguales[[i]])) anadir_error(estado, "cabeceras cromosomicas distintas")
    checks <- c(cabeceras_iguales[[i]], coordenadas_iguales[[i]],
                identical(duplicado, FALSE), completa, estado$ordenado,
                estado$en_rango, estado$hebra_positiva)
    limitacion <- if (!completa) "No se puede certificar ausencia de duplicados: archivo desordenado o lectura incompleta." else ""
    data.frame(file = basename(archivos[[i]]), n_records = estado$n_records,
               chromosome_headers_identical = cabeceras_iguales[[i]],
               coordinates_identical = coordenadas_iguales[[i]],
               duplicate_coordinates = duplicado, duplicate_check_complete = completa,
               positions_ordered = estado$ordenado, positions_in_bounds = estado$en_rango,
               all_positive_strand = estado$hebra_positiva,
               overall_ok = isTRUE(all(checks)),
               error = paste(estado$error, collapse = " | "), limitation = limitacion,
               stringsAsFactors = FALSE)
  })
  tabla <- do.call(rbind, filas)
  names(tabla) <- columnas_validacion_dnmtools
  write.table(tabla, salida, sep = "\t", quote = FALSE, row.names = FALSE,
              na = "NA", fileEncoding = "UTF-8")
  message("Validacion DNMTools: ", nrow(tabla), " archivo(s) -> ", salida)
  if (!all(tabla$overall_ok)) stop("La validacion DNMTools encontro fallos; revise: ", salida,
                                  call. = FALSE)
  invisible(tabla)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 2L || length(args) > 3L) {
    stop("Uso: Rscript --vanilla scripts/validate_dnmtools.R carpeta salida.tsv [lineas_por_bloque]",
         call. = FALSE)
  }
  validar_dnmtools(args[[1L]], args[[2L]],
                   if (length(args) == 3L) as.numeric(args[[3L]]) else 100000L)
}
