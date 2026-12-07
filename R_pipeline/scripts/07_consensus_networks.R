# LORE 07 | Consensus Networks
# Compare subsets against the full reference and retain observed edges present in at least 70% of the 100 subsets.
# Input: 06 selected edges.
# Output: results/07_recto_estabilidad: recurrence, consensus, Jaccard and recovery.
# Run from the R_pipeline directory. Original internal file and column names are retained.


# Set recurrence threshold and inputs.
diagnosticos <- c("CD", "UC", "nonIBD")
umbral_recurrencia <- 70
umbrales_exploracion <- c(30, 40, 50, 60, 70, 80, 90, 100)
n_corridas <- 100L
entrada <- "results/06_recto_MI"
salida <- "results/07_recto_estabilidad"
dir.create(salida, recursive = TRUE, showWarnings = FALSE)
comparaciones <- data.frame()
resumen <- data.frame()
exploracion <- data.frame()


# Compare each observed subset with the full reference.
for (diagnostico in diagnosticos) {
  base <- file.path(entrada, diagnostico)
  ref <- read.csv(file.path(base, "completa", "por_corrida", "aristas_0000.csv"),
                  stringsAsFactors = FALSE)
  ref_claves <- paste(ref$from, ref$to, sep = "|")
  lista_aristas <- vector("list", n_corridas)
  for (r in seq_len(n_corridas)) {
    archivo <- file.path(base, "submuestra", "por_corrida", sprintf("aristas_%04d.csv", r))
    a <- read.csv(archivo, stringsAsFactors = FALSE)
    claves <- paste(a$from, a$to, sep = "|")
    comunes <- length(intersect(ref_claves, claves))
    union_n <- length(union(ref_claves, claves))
    comparaciones <- rbind(comparaciones, data.frame(
      diagnostico = diagnostico, repeticion = r,
      aristas_completa = nrow(ref), aristas_submuestra = nrow(a),
      comunes = comunes, jaccard_pct = 100 * comunes / union_n,
      recuperacion_pct = 100 * comunes / length(ref_claves)))
    a$repeticion <- r
    lista_aristas[[r]] <- a[, c("from", "to", "MI", "repeticion")]
  }

# Count edge recurrence across the subsets.
  todas <- do.call(rbind, lista_aristas)
  frecuencia <- aggregate(todas$repeticion, by = list(from = todas$from, to = todas$to),
                          FUN = length)
  names(frecuencia)[3] <- "repeticiones"
  medias <- aggregate(todas$MI, by = list(from = todas$from, to = todas$to), FUN = median)
  names(medias)[3] <- "MI_mediana_si_seleccionada"
  frecuencia <- merge(frecuencia, medias, by = c("from", "to"))
  frecuencia$recurrencia_pct <- 100 * frecuencia$repeticiones / n_corridas
  frecuencia$en_completa <- paste(frecuencia$from, frecuencia$to, sep = "|") %in% ref_claves
  frecuencia <- frecuencia[order(-frecuencia$repeticiones, -frecuencia$MI_mediana_si_seleccionada), ]

# Retain observed consensus edges and explore alternative recurrence cutoffs.
  consenso <- frecuencia[frecuencia$recurrencia_pct >= umbral_recurrencia, , drop = FALSE]
  write.csv(frecuencia, file.path(salida, paste0("7_aristas_recurrencia_", diagnostico, ".csv")), row.names = FALSE)
  write.csv(consenso, file.path(salida, paste0("7_aristas_consenso_", diagnostico, ".csv")), row.names = FALSE)
  for (u in umbrales_exploracion) {
    exploracion <- rbind(exploracion, data.frame(
      diagnostico = diagnostico, umbral_pct = u,
      aristas = sum(frecuencia$recurrencia_pct >= u)))
  }

# Summarize Jaccard similarity and edge recovery.
  b <- comparaciones[comparaciones$diagnostico == diagnostico, ]
  resumen <- rbind(resumen, data.frame(
    diagnostico = diagnostico, reconstrucciones = n_corridas,
    aristas_completa = nrow(ref), aristas_distintas = nrow(frecuencia),
    aristas_consenso = nrow(consenso), aristas_consenso_en_completa = sum(consenso$en_completa),
    jaccard_mediana_pct = median(b$jaccard_pct),
    jaccard_Q1_pct = as.numeric(quantile(b$jaccard_pct, .25)),
    jaccard_Q3_pct = as.numeric(quantile(b$jaccard_pct, .75)),
    recuperacion_mediana_pct = median(b$recuperacion_pct)))
}
write.csv(comparaciones, file.path(salida, "7_comparaciones.csv"), row.names = FALSE)
write.csv(resumen, file.path(salida, "7_resumen.csv"), row.names = FALSE)
write.csv(exploracion, file.path(salida, "7_exploracion_recurrencia.csv"), row.names = FALSE)
