# LORE 08A | Topological sensitivity and final Jaccard figure
# Recovered from the earlier corrected 08 version. No MI is recalculated.
# Input: 06 reference/subset edges and run controls; 07 Jaccard comparisons.
# Output: Figure S1 and the tables used for Supplementary Table S2.

library(igraph)
diagnosticos <- c("nonIBD", "UC", "CD")
entrada_MI <- "results/06_recto_MI"
entrada_estabilidad <- "results/07_recto_estabilidad"
salida <- "results/08_recto_tablas_figuras"
dir.create(salida, recursive = TRUE, showWarnings = FALSE)
n_corridas <- 100L
orden_jaccard <- c("nonIBD", "CD", "UC")
colores <- c(nonIBD = "#008B8B", UC = "#28568A", CD = "#B53A65")
colores_jaccard <- colores
dpi_jaccard <- 300L

# Plot the final Jaccard boxplot at 300 dpi.
comparaciones <- read.csv(file.path(entrada_estabilidad, "7_comparaciones.csv"))
comparaciones$diagnostico <- factor(comparaciones$diagnostico, levels = orden_jaccard)
for (formato in c("pdf", "png")) {
  archivo <- file.path(salida, paste0("FIG_8_Jaccard.", formato))
  if (formato == "pdf") pdf(archivo, width = 7, height = 5, useDingbats = FALSE)
  if (formato == "png") png(archivo, width = 7 * dpi_jaccard, height = 5 * dpi_jaccard, res = dpi_jaccard)
  par(mar = c(4.3, 4.8, 1, 1), cex.axis = 1.15, cex.lab = 1.2, las = 1)
  boxplot(jaccard_pct ~ diagnostico, data = comparaciones,
    col = unname(colores_jaccard[orden_jaccard]), border = "#35404A",
    ylab = "Jaccard similarity (%)", xlab = "Diagnosis", main = "",
    boxwex = 0.55, outline = TRUE, outpch = 16, outcex = 0.65)
  dev.off()
}

# Compute topology of the full reference and every subset.
topologia <- data.frame()
for (diagnostico in diagnosticos) {
  for (r in 0:n_corridas) {
    etapa <- if (r == 0L) "completa" else "submuestra"
    carpeta <- file.path(entrada_MI, diagnostico, etapa, "por_corrida")
    nombre <- sprintf("%04d", r)
    a <- read.csv(file.path(carpeta, paste0("aristas_", nombre, ".csv")), stringsAsFactors = FALSE)
    control <- read.csv(file.path(carpeta, paste0("control_", nombre, ".csv")), stringsAsFactors = FALSE)
    red_sens <- graph_from_data_frame(a[, c("from", "to")], directed = FALSE)
    grados_sens <- degree(red_sens)
    micro_sens <- startsWith(as.character(V(red_sens)$name), "micro__")
    comp_sens <- components(red_sens)
    mayor_sens <- if (vcount(red_sens) > 0) max(comp_sens$csize) else 0L
    mayor_pct <- if (vcount(red_sens) > 0) 100 * mayor_sens / vcount(red_sens) else NA_real_
    topologia <- rbind(topologia, data.frame(
      diagnostico = diagnostico, red = etapa, repeticion = r,
      pacientes = control$pacientes[1], aristas = ecount(red_sens),
      nodos = vcount(red_sens), microorganismos = sum(micro_sens),
      genes = sum(!micro_sens), componentes = comp_sens$no,
      mayor_componente = mayor_sens, mayor_componente_pct = mayor_pct,
      grado_medio_micro = if (any(micro_sens)) mean(grados_sens[micro_sens]) else NA_real_,
      grado_medio_genes = if (any(!micro_sens)) mean(grados_sens[!micro_sens]) else NA_real_))
  }
}
write.csv(topologia, file.path(salida, "8_topologia_por_red.csv"), row.names = FALSE)

# Summarize the subset distributions with medians and quartiles.
resumen_topologia <- data.frame()
propiedades <- c("aristas", "nodos", "microorganismos", "genes", "componentes",
                 "mayor_componente", "mayor_componente_pct",
                 "grado_medio_micro", "grado_medio_genes")
for (diagnostico in diagnosticos) {
  ref <- topologia[topologia$diagnostico == diagnostico & topologia$red == "completa", ]
  submuestras <- topologia[topologia$diagnostico == diagnostico & topologia$red == "submuestra", ]
  for (propiedad in propiedades) {
    valores <- submuestras[[propiedad]]
    cuartiles <- quantile(valores, probs = c(0.25, 0.75), na.rm = TRUE, names = FALSE)
    resumen_topologia <- rbind(resumen_topologia, data.frame(
      diagnostico = diagnostico, metrica = propiedad,
      pacientes_completa = ref$pacientes[1],
      pacientes_submuestra = median(submuestras$pacientes),
      n_submuestras = nrow(submuestras),
      valor_completa = ref[[propiedad]][1],
      mediana_submuestras = median(valores, na.rm = TRUE),
      Q1_submuestras = cuartiles[1], Q3_submuestras = cuartiles[2]))
  }
}
write.csv(resumen_topologia, file.path(salida, "8_resumen_topologico.csv"), row.names = FALSE)
