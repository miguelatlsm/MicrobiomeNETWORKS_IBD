# LORE 10B | Null Mutual Information
# Repeat MI estimation and thresholding on each permuted subset; save null MI for all evaluable observed consensus candidates.
# Input: 04 normalized matrix, 07 consensus and 10A permutations.
# Output: results/10_recto_modelo_nulo: null edges, candidate MI and optional full matrices.
# Run from the R_pipeline directory. Original internal file and column names are retained.

library(knnmi)


# Set MI and storage parameters.
n_corridas <- 100L
diagnosticos <- c("CD", "UC", "nonIBD")
percentil <- 99.5
k_vecinos <- 3L
semilla_MI <- 42L
guardar_mi_completa <- TRUE
entrada <- "results/04_normalizacion/04_matriz_normalizada_minima.csv"
carpeta_consenso <- "results/07_recto_estabilidad"
salida <- "results/10_recto_modelo_nulo"


# Load the normalized omics matrix.
datos <- read.csv(entrada, stringsAsFactors = FALSE, check.names = FALSE)
micro_nombres <- names(datos)[startsWith(names(datos), "micro__")]
genes_nombres <- names(datos)[startsWith(names(datos), "tx__")]
micro_total <- as.matrix(datos[, micro_nombres, drop = FALSE])
genes_total <- as.matrix(datos[, genes_nombres, drop = FALSE])


# Estimate null MI within each permuted subset.
for (diagnostico in diagnosticos) {
  candidatos <- read.csv(file.path(carpeta_consenso,
                           paste0("7_aristas_consenso_", diagnostico, ".csv")),
                         stringsAsFactors = FALSE)
  carpeta <- file.path(salida, diagnostico)
  dir.create(file.path(carpeta, "aristas_nulas"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(carpeta, "mi_candidatas_nulas"), recursive = TRUE, showWarnings = FALSE)
  if (guardar_mi_completa) dir.create(file.path(carpeta, "mi_completa_nula"), recursive = TRUE, showWarnings = FALSE)

  for (r in seq_len(n_corridas)) {
    archivo_a <- file.path(carpeta, "aristas_nulas", sprintf("aristas_%04d.csv", r))
    archivo_m <- file.path(carpeta, "mi_candidatas_nulas", sprintf("mi_%04d.csv", r))
    archivo_rds <- file.path(carpeta, "mi_completa_nula", sprintf("mi_%04d.rds", r))

    if (!(file.exists(archivo_a) && file.exists(archivo_m) &&
          (!guardar_mi_completa || file.exists(archivo_rds)))) {
      perm <- read.csv(file.path(carpeta, "permutaciones",
                       sprintf("permutacion_%04d.csv", r)), stringsAsFactors = FALSE)
      filas_micro <- match(perm$micro_id, datos$External_ID_micro)
      filas_genes <- match(perm$rna_id_permutado, datos$External_ID_trans)
      micro <- micro_total[filas_micro, , drop = FALSE]
      genes <- genes_total[filas_genes, , drop = FALSE]
      micro <- micro[, apply(micro, 2, var) > 0, drop = FALSE]
      genes <- genes[, apply(genes, 2, var) > 0, drop = FALSE]
      mi <- matrix(NA_real_, nrow = ncol(micro), ncol = ncol(genes),
                   dimnames = list(colnames(micro), colnames(genes)))
      micro_t <- t(micro)
      set.seed(semilla_MI)
      for (j in seq_len(ncol(genes))) {
        valores <- knnmi::mutual_inf_cc(genes[, j], micro_t, k = k_vecinos)
        mi[, j] <- pmax(0, valores)
      }
      corte <- as.numeric(quantile(mi, percentil / 100, names = FALSE))
      posiciones <- which(mi >= corte, arr.ind = TRUE)
      aristas <- data.frame(from = rownames(mi)[posiciones[, 1]],
                            to = colnames(mi)[posiciones[, 2]],
                            MI = as.numeric(mi[posiciones]), stringsAsFactors = FALSE)


# Extract null MI for observed consensus candidates, including unselected pairs.
      indice_micro <- match(candidatos$from, rownames(mi))
      indice_gen <- match(candidatos$to, colnames(mi))
      valores_candidatos <- rep(NA_real_, nrow(candidatos))
      validas <- which(!is.na(indice_micro) & !is.na(indice_gen))
      valores_candidatos[validas] <- mi[cbind(indice_micro[validas], indice_gen[validas])]
      resultado_mi <- data.frame(from = candidatos$from, to = candidatos$to,
                                 MI_nula = valores_candidatos, stringsAsFactors = FALSE)

# Save the null matrix and required CSV files.
      if (guardar_mi_completa) saveRDS(mi, archivo_rds)
      write.csv(resultado_mi, archivo_m, row.names = FALSE)
      write.csv(aristas, archivo_a, row.names = FALSE)
      rm(micro, genes, mi, micro_t, aristas, resultado_mi)
    }

  }
}
