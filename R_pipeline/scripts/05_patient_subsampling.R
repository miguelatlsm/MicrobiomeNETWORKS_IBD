# LORE 05 | Patient Subsampling
# Select one valid rectal biopsy pair per participant and generate 100 distinct subsets of approximately 80% of each diagnostic cohort.
# Input: 04 normalized matrix.
# Output: results/05_recto_cohortes: cohorts, combinations and summary.
# Run from the R_pipeline directory. Original internal file and column names are retained.


# Set subset fraction, number of runs and seed.
fraccion <- 0.80
n_corridas <- 100L
semilla <- 2026L
diagnosticos <- c("CD", "UC", "nonIBD")
entrada <- "results/04_normalizacion/04_matriz_normalizada_minima.csv"
salida <- "results/05_recto_cohortes"
dir.create(salida, recursive = TRUE, showWarnings = FALSE)

datos <- read.csv(entrada, check.names = FALSE, stringsAsFactors = FALSE)
micro_nombres <- names(datos)[startsWith(names(datos), "micro__")]
genes_nombres <- names(datos)[startsWith(names(datos), "tx__")]
columnas <- c("Participant ID", "diagnosis", "biopsy_location",
              "External_ID_micro", "External_ID_trans")


# Select rectal biopsy candidates.
filas <- which(tolower(trimws(as.character(datos$biopsy_location))) == "rectum" &
               datos$diagnosis %in% diagnosticos &
               !is.na(datos[["Participant ID"]]) &
               !is.na(datos$External_ID_micro) & !is.na(datos$External_ID_trans))
cohortes <- data.frame(
  tejido = "Rectum", diagnostico = as.character(datos$diagnosis[filas]),
  paciente = as.character(datos[["Participant ID"]][filas]),
  visita = if ("visit_num" %in% names(datos)) datos$visit_num[filas] else NA,
  semana = if ("week_num" %in% names(datos)) datos$week_num[filas] else NA,
  micro_id = as.character(datos$External_ID_micro[filas]),
  rna_id = as.character(datos$External_ID_trans[filas]),
  fila_matriz = filas, stringsAsFactors = FALSE)


# Exclude invalid or empty normalized libraries.
valida <- logical(nrow(cohortes))
for (i in seq_len(nrow(cohortes))) {
  f <- cohortes$fila_matriz[i]
  m <- as.numeric(unlist(datos[f, micro_nombres, drop = FALSE], use.names = FALSE))
  g <- as.numeric(unlist(datos[f, genes_nombres, drop = FALSE], use.names = FALSE))
  valida[i] <- all(is.finite(m)) && all(is.finite(g)) && sum(m) > 0 && sum(g) > 0
}
cohortes <- cohortes[valida, , drop = FALSE]

# Choose the first valid biopsy per patient in the specified order.
cohortes <- cohortes[order(cohortes$diagnostico, cohortes$paciente,
                            cohortes$visita, cohortes$semana, cohortes$micro_id,
                            na.last = TRUE), , drop = FALSE]
cohortes <- cohortes[!duplicated(cohortes$paciente), , drop = FALSE]
cohortes$fila_matriz <- NULL
rownames(cohortes) <- NULL


# Generate full reference and distinct patient subsets.
combinaciones <- data.frame()
resumen <- data.frame()
for (d in seq_along(diagnosticos)) {
  diagnostico <- diagnosticos[d]
  base <- cohortes[cohortes$diagnostico == diagnostico, , drop = FALSE]
  n_total <- nrow(base)
  n_seleccion <- as.integer(round(fraccion * n_total))
  posibles <- choose(n_total, n_seleccion)
  completa <- base
  completa$etapa <- "completa"
  completa$repeticion <- 0L
  combinaciones <- rbind(combinaciones, completa)
  set.seed(semilla + 10L * d)
  elegidas <- character()
  for (r in seq_len(n_corridas)) {
    repeat {
      pacientes <- sort(sample(base$paciente, n_seleccion, replace = FALSE))
      clave <- paste(pacientes, collapse = "|")
      if (!(clave %in% elegidas)) break
    }
    elegidas <- c(elegidas, clave)
    seleccion <- base[match(pacientes, base$paciente), , drop = FALSE]
    seleccion$etapa <- "submuestra"
    seleccion$repeticion <- r
    combinaciones <- rbind(combinaciones, seleccion)
  }
  resumen <- rbind(resumen, data.frame(
    diagnostico = diagnostico, pacientes_totales = n_total,
    pacientes_submuestra = n_seleccion, fraccion_real_pct = 100 * n_seleccion / n_total,
    combinaciones_posibles = posibles, combinaciones_elegidas = n_corridas))
}

# Export cohorts and run assignments.
combinaciones <- combinaciones[, c("tejido", "diagnostico", "etapa", "repeticion",
                                 "paciente", "visita", "semana", "micro_id", "rna_id")]

archivo <- file.path(salida, "05_combinaciones.csv")
write.csv(cohortes, file.path(salida, "05_cohortes.csv"), row.names = FALSE)
write.csv(combinaciones, archivo, row.names = FALSE)
write.csv(resumen, file.path(salida, "05_resumen.csv"), row.names = FALSE)
