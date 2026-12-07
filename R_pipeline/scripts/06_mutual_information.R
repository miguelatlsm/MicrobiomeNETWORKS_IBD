# LORE 06 | Mutual Information
# Estimate continuous mutual information (k = 3) for the full cohort and each subset. Exclude constant features within each run; retain MI at or above the 99.5th percentile.
# Input: 04 normalized matrix and 05 combinations.
# Output: results/06_recto_MI: edges, run controls and full MI matrices.
# Run from the R_pipeline directory. Original internal file and column names are retained.


# Set MI parameters and inputs.
library(knnmi)
diagnosticos <- c("CD", "UC", "nonIBD")
etapas <- c("completa", "submuestra")
n_corridas_hasta <- 100L
percentil <- 99.5
k_vecinos <- 3L
semilla_MI <- 42L
guardar_mi <- TRUE
entrada <- "results/04_normalizacion/04_matriz_normalizada_minima.csv"
archivo_cohortes <- "results/05_recto_cohortes/05_combinaciones.csv"
salida <- "results/06_recto_MI"
dir.create(salida, recursive = TRUE, showWarnings = FALSE)
cohortes <- read.csv(archivo_cohortes, stringsAsFactors = FALSE)
datos <- read.csv(entrada, stringsAsFactors = FALSE, check.names = FALSE)
micro_nombres <- names(datos)[startsWith(names(datos), "micro__")]
genes_nombres <- names(datos)[startsWith(names(datos), "tx__")]
micro_total <- as.matrix(datos[, micro_nombres, drop = FALSE])
genes_total <- as.matrix(datos[, genes_nombres, drop = FALSE])


# Process each diagnosis, reference cohort and subset.
for (diagnostico in diagnosticos) {
  for (etapa in etapas) {
    lista <- cohortes[cohortes$diagnostico == diagnostico & cohortes$etapa == etapa, ]
    corridas <- if (etapa == "completa") 0L else seq_len(n_corridas_hasta)
    carpeta <- file.path(salida, diagnostico, etapa)
    dir.create(file.path(carpeta, "por_corrida"), recursive = TRUE, showWarnings = FALSE)
    if (guardar_mi) dir.create(file.path(carpeta, "mi_completa"), showWarnings = FALSE)

# Resume from completed runs when possible.
    for (r in corridas) {
      seleccion <- lista[lista$repeticion == r, ]
      ids <- paste(sort(seleccion$paciente), collapse = "|")
      nombre <- sprintf("%04d", r)
      archivo_a <- file.path(carpeta, "por_corrida", paste0("aristas_", nombre, ".csv"))
      archivo_c <- file.path(carpeta, "por_corrida", paste0("control_", nombre, ".csv"))
      archivo_mi <- file.path(carpeta, "mi_completa", paste0("mi_", nombre, ".rds"))
      if (file.exists(archivo_a) && file.exists(archivo_c) &&
          (!guardar_mi || file.exists(archivo_mi))) next
      filas <- match(as.character(seleccion$micro_id), as.character(datos$External_ID_micro))
      micro <- micro_total[filas, , drop = FALSE]
      genes <- genes_total[filas, , drop = FALSE]

# Remove constant features within the current run.
      micro <- micro[, apply(micro, 2, var) > 0, drop = FALSE]
      genes <- genes[, apply(genes, 2, var) > 0, drop = FALSE]

# Estimate MI across all evaluable microbial and gene pairs.
      mi <- matrix(NA_real_, ncol(micro), ncol(genes),
                   dimnames = list(colnames(micro), colnames(genes)))
      micro_t <- t(micro)
      set.seed(semilla_MI)
      for (j in seq_len(ncol(genes))) {
        valores <- knnmi::mutual_inf_cc(genes[, j], micro_t, k = k_vecinos)
        mi[, j] <- pmax(0, valores)
      }

# Retain pairs at or above the percentile threshold.
      umbral <- as.numeric(quantile(mi, percentil / 100, names = FALSE))
      posiciones <- which(mi >= umbral, arr.ind = TRUE)
      aristas <- data.frame(from = rownames(mi)[posiciones[, 1]],
                           to = colnames(mi)[posiciones[, 2]],
                           MI = as.numeric(mi[posiciones]))

# Save full MI matrices, edge lists and run controls.
      control <- data.frame(diagnostico = diagnostico, etapa = etapa,
                            repeticion = r, pacientes = nrow(seleccion), pacientes_ids = ids,
                            micro_evaluados = ncol(micro), genes_evaluados = ncol(genes),
                            pares_MI = length(mi), percentil = percentil,
                            umbral_MI = umbral, aristas = nrow(aristas))
      if (guardar_mi) saveRDS(mi, archivo_mi, compress = "gzip")
      write.csv(aristas, archivo_a, row.names = FALSE)
      write.csv(control, archivo_c, row.names = FALSE)
      rm(mi, micro_t, micro, genes, aristas)
    }
  }
}
