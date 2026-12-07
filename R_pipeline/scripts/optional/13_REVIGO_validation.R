# LORE 13 | Revigo Validation
# Optional audit of manual REVIGO downloads against input lists and enrichment values, including documented obsolete GO IDs. Not used by script 14.
# Input: 12 manifest, significant GO results and TXT lists; original REVIGO TSV files.
# Output: results/13_validacion_REVIGO: audit and validation reports.
# Run from the R_pipeline directory. Original internal file and column names are retained.


# Set paths and audit tolerances.
entrada <- "results/12_enriquecimiento_GO"
manual <- "results/12B_revigo_manual"
salida <- "results/13_validacion_REVIGO"
listas_esperadas <- 71
umbral <- 0.7
tolerancia <- 0.000051
dir.create(salida, recursive = TRUE, showWarnings = FALSE)


# Document obsolete GO terms and official replacements.
obsoletos <- data.frame(
  original = c("GO:0031055", "GO:0034508", "GO:0061077", "GO:0009065",
               "GO:0035064", "GO:0006486", "GO:0043413", "GO:0070085",
               "GO:0005342", "GO:0008514", "GO:0016796", "GO:0043225"),
  reemplazo = c("GO:0034080", NA, "GO:0006457", NA, NA, "GO:0009101",
                NA, NA, "GO:0022857", "GO:0022857", NA, "GO:0042626"))
obsoletos$fuente <- paste0("https://amigo.geneontology.org/amigo/term/", obsoletos$original)
write.csv(obsoletos, file.path(salida, "13_GO_obsoletos_documentados.csv"), row.names = FALSE)


# Load the manifest and enrichment data.
manifest <- read.csv(file.path(entrada, "12_manifest_REVIGO.csv"))
go <- read.csv(file.path(entrada, "12_GO_significativos.csv"))
manifest$nombre <- tools::file_path_sans_ext(basename(gsub("\\", "/", manifest$archivo, fixed = TRUE)))
registro <- manifest[, c("diagnostico", "microorganismo", "ontologia", "nombre", "terminos")]
clave <- paste(registro$diagnostico, registro$nombre)
stopifnot(nrow(registro) > 0, !anyDuplicated(clave))
registro$estado <- "PENDIENTE"
registro$TSV <- NA_character_
registro$detalle <- ""
asignados <- character()
control <- data.frame(diagnostico = character(), archivo = character(),
  GO_original = character(), GO_ID = character(), p_original = numeric(),
  valor_REVIGO = numeric(), diferencia = numeric(), estado = character(),
  nivel = character())
incidencias <- data.frame(diagnostico = character(), archivo = character(),
  motivo = character(), GO_original = character(), GO_REVIGO = character(),
  nivel = character(), detalle = character())
mapeo <- data.frame(diagnostico = character(), microorganismo = character(),
  ontologia = character(), archivo = character(), GO_ID = character(),
  funcion = character(), GO_original = character(), GO_origenes = character(),
  p_ajustada = numeric(), valor_REVIGO = numeric(), dispensability = numeric(),
  representante_REVIGO = character(), representante = logical(),
  genes_coincidentes = character(), cantidad_genes = integer())


# Audit each manual download against its input list.
for (i in seq_len(nrow(registro))) {
  d <- registro$diagnostico[i]
  micro <- registro$microorganismo[i]
  ont <- registro$ontologia[i]
  nombre <- registro$nombre[i]
  txt <- file.path(entrada, d, "REVIGO", paste0(nombre, ".txt"))
  archivos <- file.path(manual, d, paste0(nombre, c("_raw.tsv", ".tsv", "_REVIGO_raw.tsv")))
  archivos <- archivos[file.exists(archivos)]
  asignados <- c(asignados, archivos)
  if (length(archivos) != 1) {
    registro$estado[i] <- if (length(archivos) == 0) "FALTA_TSV" else "TSV_DUPLICADO"
    registro$detalle[i] <- if (length(archivos) == 0) paste0(nombre, "_raw.tsv") else paste(basename(archivos), collapse = " | ")
    next
  }
  registro$TSV[i] <- archivos[1]
  original <- try(read.table(txt, sep = "\t", header = FALSE,
                             col.names = c("GO_ID", "p_original")), silent = TRUE)
  revigo <- try(read.delim(archivos[1], colClasses = "character",
                          check.names = FALSE, fileEncoding = "UTF-8-BOM"), silent = TRUE)
  if (inherits(original, "try-error")) {
    registro$estado[i] <- "REVISAR_TXT"
    registro$detalle[i] <- "No se pudo leer el TXT original"
    next
  }
  if (inherits(revigo, "try-error") || nrow(revigo) == 0) {
    registro$estado[i] <- "REVISAR_TSV"
    registro$detalle[i] <- "TSV vacio o ilegible"
    next
  }
  columnas <- c("TermID", "Name", "Value", "Dispensability", "Representative")
  if (!all(columnas %in% names(revigo))) {
    registro$estado[i] <- "REVISAR_COLUMNAS"
    registro$detalle[i] <- paste(setdiff(columnas, names(revigo)), collapse = " | ")
    next
  }
  original$GO_ID <- trimws(original$GO_ID)
  original$p_original <- suppressWarnings(as.numeric(original$p_original))
  tabla <- data.frame(GO_ID = trimws(revigo$TermID), funcion = trimws(revigo$Name),
    valor_REVIGO = suppressWarnings(as.numeric(revigo$Value)),
    dispensability = suppressWarnings(as.numeric(revigo$Dispensability)),
    representante_REVIGO = trimws(revigo$Representative))
  repetidos <- unique(tabla$GO_ID[duplicated(tabla$GO_ID)])
  if (length(repetidos) > 0) {
    registro$estado[i] <- "GO_DUPLICADO"
    registro$detalle[i] <- paste(repetidos, collapse = " | ")
    next
  }
  if (nrow(original) != registro$terminos[i] || anyDuplicated(original$GO_ID) ||
      anyNA(original$GO_ID) || any(!grepl("^GO:[0-9]{7}$", original$GO_ID)) ||
      any(!is.finite(original$p_original) | original$p_original <= 0 | original$p_original >= 0.05)) {
    registro$estado[i] <- "REVISAR_TXT"
    registro$detalle[i] <- "Cantidad, GO duplicado/invalido o p original invalida"
    next
  }
  if (anyNA(tabla$GO_ID) || any(!grepl("^GO:[0-9]{7}$", tabla$GO_ID)) ||
      any(!is.finite(tabla$valor_REVIGO)) || any(tabla$valor_REVIGO >= 0) ||
      any(!is.finite(tabla$dispensability) | tabla$dispensability < 0) ||
      anyNA(tabla$funcion) || any(!nzchar(tabla$funcion)) ||
      anyNA(tabla$representante_REVIGO) || any(!nzchar(tabla$representante_REVIGO))) {
    registro$estado[i] <- "REVISAR_TSV"
    registro$detalle[i] <- "GO, Value, Name, Dispensability o Representative invalido"
    next
  }
  genes <- go[go$diagnostico == d & go$microorganismo == micro & go$ontologia == ont, ]
  pos <- match(original$GO_ID, genes$GO_ID)
  if (anyDuplicated(genes$GO_ID) || !setequal(original$GO_ID, genes$GO_ID) ||
      anyNA(pos) || any(!is.finite(genes$p_ajustada[pos]) | genes$p_ajustada[pos] <= 0) ||
      any(abs(log10(genes$p_ajustada[pos]) - log10(original$p_original)) > 1e-10)) {
    registro$estado[i] <- "REVISAR_ENRIQUECIMIENTO"
    registro$detalle[i] <- "El TXT y 12_GO_significativos.csv no coinciden"
    next
  }


# Compare GO identifiers and adjusted p values.
  pos_obsoleto <- match(original$GO_ID, obsoletos$original)
  reemplazo <- obsoletos$reemplazo[pos_obsoleto]
  destino <- match(original$GO_ID, tabla$GO_ID)
  faltantes <- is.na(destino)
  destino[faltantes] <- match(reemplazo[faltantes], tabla$GO_ID)
  datos <- data.frame(diagnostico = d, archivo = nombre,
    GO_original = original$GO_ID, GO_ID = tabla$GO_ID[destino],
    p_original = original$p_original, valor_REVIGO = tabla$valor_REVIGO[destino])
  datos$diferencia <- abs(log10(datos$p_original) - datos$valor_REVIGO)
  datos$estado <- "GO_FALTANTE"
  datos$nivel <- "ERROR"
  omitidos <- is.na(destino) & !is.na(pos_obsoleto)
  datos$estado[omitidos] <- "GO_OBSOLETO"
  datos$nivel[omitidos] <- "AVISO"
  tabla$GO_original <- NA_character_
  tabla$GO_origenes <- NA_character_
  tabla$p_ajustada <- NA_real_
  tabla$genes_coincidentes <- NA_character_
  tabla$cantidad_genes <- NA_integer_
  for (j in seq_len(nrow(tabla))) {
    origenes <- which(destino == j)
    if (length(origenes) == 0) {
      datos <- rbind(datos, data.frame(diagnostico = d, archivo = nombre,
        GO_original = NA_character_, GO_ID = tabla$GO_ID[j], p_original = NA_real_,
        valor_REVIGO = tabla$valor_REVIGO[j], diferencia = NA_real_,
        estado = "GO_NO_CORRESPONDE", nivel = "ERROR"))
      next
    }
    iguales <- origenes[datos$diferencia[origenes] <= tolerancia]
    if (length(iguales) == 0) {
      datos$estado[origenes] <- "P_DIFERENTE"
      next
    }
    datos$estado[iguales] <- ifelse(datos$GO_original[iguales] == tabla$GO_ID[j], "OK", "GO_SUSTITUIDO")
    datos$nivel[iguales] <- ifelse(datos$estado[iguales] == "OK", "OK", "AVISO")
    fusionados <- setdiff(origenes, iguales)
    datos$estado[fusionados] <- "GO_FUSIONADO"
    datos$nivel[fusionados] <- "AVISO"
    tabla$GO_original[j] <- paste(original$GO_ID[iguales], collapse = " | ")
    tabla$GO_origenes[j] <- paste(original$GO_ID[origenes], collapse = " | ")
    tabla$p_ajustada[j] <- original$p_original[iguales[1]]
    lista_genes <- unique(unlist(strsplit(genes$genes_coincidentes[pos[iguales]], "/", fixed = TRUE)))
    lista_genes <- lista_genes[!is.na(lista_genes) & nzchar(lista_genes)]
    tabla$genes_coincidentes[j] <- paste(lista_genes, collapse = "/")
    tabla$cantidad_genes[j] <- length(lista_genes)
  }
  control <- rbind(control, datos)
  altos <- which(tabla$dispensability > 1)
  if (length(altos) > 0) {
    incidencias <- rbind(incidencias, data.frame(diagnostico = d, archivo = nombre,
      motivo = "DISP_MAYOR_1", GO_original = tabla$GO_original[altos],
      GO_REVIGO = tabla$GO_ID[altos], nivel = "AVISO",
      detalle = paste("Dispensability =", tabla$dispensability[altos])))
  }
  if (any(datos$nivel == "ERROR")) {
    registro$estado[i] <- "REVISAR_GO_P"
    registro$detalle[i] <- paste(unique(datos$estado[datos$nivel == "ERROR"]), collapse = " | ")
    next
  }


# Identify representatives and write the validated mapping.
  tabla$representante <- tolower(tabla$representante_REVIGO) == "null"
  otros <- which(!tabla$representante)
  asignacion <- tabla$representante_REVIGO[otros]
  asignacion <- sub("^GO:", "", asignacion)
  ids_rep <- paste0("GO:", sprintf("%07d", suppressWarnings(as.integer(asignacion))))
  if (length(otros) > 0) {
    malos <- !grepl("^[0-9]{1,7}$", asignacion) | !ids_rep %in% tabla$GO_ID[tabla$representante]
    if (any(malos)) {
      registro$estado[i] <- "REVISAR_REPRESENTANTE"
      registro$detalle[i] <- paste(tabla$GO_ID[otros[malos]], collapse = " | ")
      next
    }
  }
  if (!any(tabla$representante) || any(tabla$representante != (tabla$dispensability < umbral))) {
    registro$estado[i] <- "REVISAR_UMBRAL"
    registro$detalle[i] <- "Representative no coincide con dispensability < 0.7"
    next
  }
  tabla$diagnostico <- d
  tabla$microorganismo <- micro
  tabla$ontologia <- ont
  tabla$archivo <- nombre
  mapeo <- rbind(mapeo, tabla[, names(mapeo)])
  registro$estado[i] <- if (any(datos$nivel == "AVISO") || length(altos) > 0) "OK_CON_AVISOS" else "OK"
  registro$detalle[i] <- paste(unique(c(datos$estado[datos$nivel == "AVISO"],
                                      if (length(altos) > 0) "DISP_MAYOR_1")), collapse = " | ")
}


# Detect extra files and duplicate downloads.
todos <- list.files(manual, pattern = "\\.tsv$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
extras <- setdiff(todos, asignados)
if (length(extras) > 0) {
  incidencias <- rbind(incidencias, data.frame(diagnostico = basename(dirname(extras)),
    archivo = basename(extras), motivo = "TSV_NO_ASIGNADO", GO_original = NA_character_,
    GO_REVIGO = NA_character_, nivel = "ERROR", detalle = "No figura en el manifiesto"))
}
if (length(todos) > 1) {
  huellas <- unname(tools::md5sum(todos))
  copias <- which(!is.na(huellas) & (duplicated(huellas) | duplicated(huellas, fromLast = TRUE)))
  for (j in copias) {
    iguales <- todos[which(huellas == huellas[j] & seq_along(todos) != j)]
    incidencias <- rbind(incidencias, data.frame(diagnostico = basename(dirname(todos[j])),
      archivo = basename(todos[j]), motivo = "CONTENIDO_DUPLICADO", GO_original = NA_character_,
      GO_REVIGO = NA_character_, nivel = "AVISO",
      detalle = paste(iguales, collapse = " | ")))
  }
}


# Export audit results.
diferencias <- control[control$nivel != "OK", ]
incidencias <- rbind(incidencias, data.frame(diagnostico = diferencias$diagnostico,
  archivo = diferencias$archivo, motivo = diferencias$estado,
  GO_original = diferencias$GO_original, GO_REVIGO = diferencias$GO_ID,
  nivel = diferencias$nivel,
  detalle = ifelse(diferencias$estado == "P_DIFERENTE",
                   paste("p original:", diferencias$p_original, "| Value:", diferencias$valor_REVIGO),
                   "")))
malos <- registro[!registro$estado %in% c("OK", "OK_CON_AVISOS", "REVISAR_GO_P"), ]
if (nrow(malos) > 0) {
  incidencias <- rbind(incidencias, data.frame(diagnostico = malos$diagnostico,
    archivo = malos$nombre, motivo = malos$estado, GO_original = NA_character_,
    GO_REVIGO = NA_character_, nivel = "ERROR", detalle = malos$detalle))
}
incidencias <- incidencias[order(match(incidencias$nivel, c("ERROR", "AVISO")),
                                  incidencias$diagnostico, incidencias$archivo, incidencias$motivo), ]
write.csv(incidencias, file.path(salida, "13_incidencias.csv"), row.names = FALSE)
write.csv(registro, file.path(salida, "13_control_archivos.csv"), row.names = FALSE)
write.csv(control, file.path(salida, "13_control_GO_p.csv"), row.names = FALSE)
write.csv(data.frame(archivo = extras), file.path(salida, "13_TSV_no_asignados.csv"), row.names = FALSE)
write.csv(mapeo, file.path(salida, "13_GO_REVIGO_validados.csv"), row.names = FALSE)
representantes <- mapeo[mapeo$representante, , drop = FALSE]
write.csv(representantes, file.path(salida, "13_representantes_preliminares.csv"), row.names = FALSE)
completo <- nrow(registro) == listas_esperadas && all(registro$estado %in% c("OK", "OK_CON_AVISOS")) &&
            length(extras) == 0 && !any(incidencias$nivel == "ERROR")
final <- representantes[rep(completo, nrow(representantes)), , drop = FALSE]
write.csv(final, file.path(salida, "13_representantes_REVIGO.csv"), row.names = FALSE)
print(table(registro$diagnostico, registro$estado))
cat("Listas validas:", sum(registro$estado %in% c("OK", "OK_CON_AVISOS")), "/", nrow(registro), "\n")
cat("Incidencias ERROR:", sum(incidencias$nivel == "ERROR"), "| AVISO:", sum(incidencias$nivel == "AVISO"), "\n")
cat("Validacion completa:", completo, "\n")
