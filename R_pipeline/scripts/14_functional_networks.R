# LORE 14 | Functional Networks
# Read representative GO terms directly from manual REVIGO TSV files; construct microorganism–function graphs and compute metrics. Associations do not establish causal regulation.
# Input: 12 manifest and results/12B_revigo_manual TSV files.
# Output: results/14_red_funcional: associations, GraphML, node metrics and exploratory figures.
# Run from the R_pipeline directory. Original internal file and column names are retained.


# Set paths and plotting parameters.
library(igraph)
archivo_manifest <- "results/12_enriquecimiento_GO/12_manifest_REVIGO.csv"
entrada_revigo <- "results/12B_revigo_manual"
salida <- "results/14_red_funcional"
dir.create(salida, recursive = TRUE, showWarnings = FALSE)
diagnosticos <- c("nonIBD", "CD", "UC")
ontologias <- c("BP", "MF")
top <- 20
colores <- c(nonIBD = "#008B8B", CD = "#B53A65", UC = "#28568A")
colores_nodos <- c(micro = "#B53A65", go = "#008B8B")
semilla <- 123
dpi <- 300
alpha_lineas <- 0.65


# Read representative terms from original REVIGO downloads.
manifest <- read.csv(archivo_manifest, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
manifest <- manifest[manifest$diagnostico %in% diagnosticos & manifest$ontologia %in% ontologias, , drop = FALSE]
revigo <- data.frame()
for (i in seq_len(nrow(manifest))) {
  nombre <- tools::file_path_sans_ext(basename(manifest$archivo[i]))
  archivo <- file.path(entrada_revigo, manifest$diagnostico[i], paste0(nombre, "_raw.tsv"))
  tabla <- read.delim(archivo, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8", na.strings = "NA")
  tabla <- tabla[which(tolower(trimws(tabla$Representative)) == "null"), , drop = FALSE]
  if (nrow(tabla) == 0) stop(paste("Sin representantes (Representative = null):", archivo))
  tabla$diagnostico <- manifest$diagnostico[i]
  tabla$microorganismo <- manifest$microorganismo[i]
  tabla$ontologia <- manifest$ontologia[i]
  tabla$GO_ID <- tabla$TermID
  tabla$funcion <- tabla$Name
  tabla$archivo_REVIGO <- archivo
  revigo <- rbind(revigo, tabla)
}

# Deduplicate associations by diagnosis, microorganism and GO ID.
asociaciones <- revigo[, c("diagnostico", "microorganismo", "ontologia", "GO_ID", "funcion"), drop = FALSE]
asociaciones <- asociaciones[!duplicated(asociaciones[, c("diagnostico", "microorganismo", "GO_ID")]), , drop = FALSE]
asociaciones <- asociaciones[order(match(asociaciones$diagnostico, diagnosticos), asociaciones$microorganismo, asociaciones$ontologia, asociaciones$GO_ID), , drop = FALSE]
write.csv(asociaciones, file.path(salida, "14_asociaciones_funcionales.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(revigo, file.path(salida, "14_detalle_REVIGO.csv"), row.names = FALSE, fileEncoding = "UTF-8")


# Build functional graphs and compute global and node metrics.
resumen <- data.frame()
nodos_todos <- data.frame()
distribucion_grado <- data.frame(diagnostico = character(), tipo = character(), grado = integer(), Pk = numeric())
distribucion_redundancia <- data.frame(diagnostico = character(), tipo = character(), redundancia = numeric(), densidad = numeric(), n_validos = integer())
for (diagnostico in diagnosticos) {
  tabla <- asociaciones[asociaciones$diagnostico == diagnostico, , drop = FALSE]
  aristas <- data.frame(from = tabla$microorganismo, to = paste0(rep("go__", nrow(tabla)), tabla$GO_ID), tabla, stringsAsFactors = FALSE)
  micro <- unique(aristas$from)
  go <- tabla[!duplicated(tabla$GO_ID), , drop = FALSE]
  nodos_micro <- data.frame(name = micro, tipo = rep("micro", length(micro)), type = rep(FALSE, length(micro)), label = micro, GO_ID = rep("", length(micro)), ontologia = rep("", length(micro)), stringsAsFactors = FALSE)
  nodos_go <- data.frame(name = paste0(rep("go__", nrow(go)), go$GO_ID), tipo = rep("go", nrow(go)), type = rep(TRUE, nrow(go)), label = go$funcion, GO_ID = go$GO_ID, ontologia = go$ontologia, stringsAsFactors = FALSE)
  nodos <- rbind(nodos_micro, nodos_go)
  red <- graph_from_data_frame(aristas, directed = FALSE, vertices = nodos)
  n <- vcount(red)
  m <- ecount(red)
  k <- degree(red)
  comp <- components(red)
  mayor <- if (n > 0) max(comp$csize) else 0
  porcentaje <- if (n > 0) 100 * mayor / n else NA_real_
  gigante <- if (n > 0) mayor > n / 2 else FALSE
  bet <- if (n > 2) betweenness(red, directed = FALSE, normalized = TRUE, weights = NA) else rep(0, n)
  vecinos <- as_adj_list(red, mode = "all")
  agrupamiento <- numeric(n)
  redundancia <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    segundos <- unique(as.integer(unlist(vecinos[as.integer(vecinos[[i]])])))
    segundos <- segundos[segundos != i]
    similitud <- numeric(length(segundos))
    for (j in seq_along(segundos)) {
      a <- as.integer(vecinos[[i]])
      b <- as.integer(vecinos[[segundos[j]]])
      similitud[j] <- length(intersect(a, b)) / length(union(a, b))
    }
    if (length(similitud) > 0) agrupamiento[i] <- mean(similitud)
    if (k[i] >= 2) {
      pares <- combn(as.integer(vecinos[[i]]), 2)
      alternativos <- 0
      for (j in seq_len(ncol(pares))) {
        comunes <- intersect(as.integer(vecinos[[pares[1, j]]]), as.integer(vecinos[[pares[2, j]]]))
        if (length(comunes) > 1) alternativos <- alternativos + 1
      }
      redundancia[i] <- alternativos / ncol(pares)
    }
  }
  V(red)$grado <- as.integer(k)
  V(red)$betweenness <- bet
  V(red)$clustering_bipartito <- agrupamiento
  V(red)$redundancia_latapy <- redundancia
  V(red)$redundancia_definida <- k >= 2
  V(red)$componente <- comp$membership
  V(red)$componente_mayor <- if (n > 0) comp$membership == which.max(comp$csize) else logical(0)
  red <- set_graph_attr(red, "diagnostico", diagnostico)
  red <- set_graph_attr(red, "nodos", n)
  red <- set_graph_attr(red, "aristas", m)
  red <- set_graph_attr(red, "componentes", comp$no)
  red <- set_graph_attr(red, "tamano_componente_mayor", mayor)
  red <- set_graph_attr(red, "porcentaje_componente_mayor", porcentaje)
  red <- set_graph_attr(red, "componente_gigante", gigante)
  nodos <- as_data_frame(red, what = "vertices")
  nodos$diagnostico <- rep(diagnostico, n)
  nodos_todos <- rbind(nodos_todos, nodos)
  resumen <- rbind(resumen, data.frame(diagnostico = diagnostico, microorganismos = sum(nodos$tipo == "micro" & k > 0), funciones_BP = sum(nodos$ontologia == "BP" & k > 0), funciones_MF = sum(nodos$ontologia == "MF" & k > 0), funciones = sum(nodos$tipo == "go" & k > 0), nodos = n, aristas = m, componentes = comp$no, componente_mayor = mayor, porcentaje_componente_mayor = porcentaje, componente_gigante = gigante))
  write.csv(aristas, file.path(salida, paste0("14_", diagnostico, "_aristas.csv")), row.names = FALSE, fileEncoding = "UTF-8")
  write.csv(nodos, file.path(salida, paste0("14_", diagnostico, "_nodos.csv")), row.names = FALSE, fileEncoding = "UTF-8")
  write_graph(red, file.path(salida, paste0("14_", diagnostico, "_red.graphml")), format = "graphml")
  for (tipo in c("micro", "go")) {
    grados <- k[nodos$tipo == tipo]
    frecuencia <- table(grados)
    distribucion_grado <- rbind(distribucion_grado, data.frame(diagnostico = rep(diagnostico, length(frecuencia)), tipo = rep(tipo, length(frecuencia)), grado = as.integer(names(frecuencia)), Pk = as.numeric(frecuencia) / sum(frecuencia)))
    valores <- redundancia[nodos$tipo == tipo & !is.na(redundancia)]
    if (length(valores) > 0) {
      h <- hist(valores, breaks = seq(0, 1, by = 0.05), plot = FALSE, include.lowest = TRUE)
      distribucion_redundancia <- rbind(distribucion_redundancia, data.frame(diagnostico = diagnostico, tipo = tipo, redundancia = h$mids, densidad = h$density, n_validos = length(valores)))
    }
  }
  for (formato in c("pdf", "png")) {
    archivo_figura <- file.path(salida, paste0("FIG_red_funcional_", diagnostico, ".", formato))
    if (formato == "pdf") pdf(archivo_figura, width = 9, height = 8)
    if (formato == "png") png(archivo_figura, width = 9, height = 8, units = "in", res = dpi)
    if (n > 0) {
      set.seed(semilla)
      posicion <- layout_with_fr(red)
      plot(red, layout = posicion, vertex.color = colores_nodos[nodos$tipo], vertex.size = 2 + 2 * sqrt(k), vertex.label = NA, vertex.frame.color = NA, edge.color = adjustcolor("grey50", alpha.f = 0.3), edge.width = 0.5, main = paste(diagnostico, "Microorganism-GO network"))
      legend("topright", legend = c("Microorganisms", "GO terms"), col = colores_nodos, pch = 19, bty = "n")
    } else {
      plot.new()
      title(main = paste(diagnostico, "No functional associations"))
    }
    dev.off()
  }
}


# Export structural summaries and distributions.
write.csv(resumen, file.path(salida, "14_resumen_redes_funcionales.csv"), row.names = FALSE)
write.csv(nodos_todos, file.path(salida, "14_metricas_nodos.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(distribucion_grado, file.path(salida, "14_distribucion_grado.csv"), row.names = FALSE)
write.csv(distribucion_redundancia, file.path(salida, "14_distribucion_redundancia.csv"), row.names = FALSE)
tabla3 <- data.frame(metrica = c("Number of edges", "Number of nodes", "Number of nodes k > 0, functions", "Number of nodes k > 0, microorganisms", "Number of connected components", "Size of the largest connected component"))
for (diagnostico in diagnosticos) {
  fila <- resumen[resumen$diagnostico == diagnostico, ]
  tabla3[[diagnostico]] <- c(fila$aristas, fila$nodos, fila$funciones, fila$microorganismos, fila$componentes, fila$componente_mayor)
}
write.csv(tabla3, file.path(salida, "TABLA_3.csv"), row.names = FALSE)


# Calculate differences in functional degree.
funciones <- nodos_todos[nodos_todos$tipo == "go", c("GO_ID", "label", "ontologia", "diagnostico", "grado"), drop = FALSE]
cambios <- funciones[!duplicated(funciones$GO_ID), c("GO_ID", "label", "ontologia"), drop = FALSE]
names(cambios)[2] <- "funcion"
for (diagnostico in diagnosticos) {
  datos <- funciones[funciones$diagnostico == diagnostico, ]
  cambios[[diagnostico]] <- datos$grado[match(cambios$GO_ID, datos$GO_ID)]
  cambios[[diagnostico]][is.na(cambios[[diagnostico]])] <- 0
}
cambios$CD_change <- cambios$CD - cambios$nonIBD
cambios$UC_change <- cambios$UC - cambios$nonIBD
cambios$max_change <- pmax(abs(cambios$CD_change), abs(cambios$UC_change))
cambios <- cambios[order(-cambios$max_change, cambios$GO_ID), , drop = FALSE]
write.csv(cambios, file.path(salida, "14_cambios_grado_GO_completo.csv"), row.names = FALSE, fileEncoding = "UTF-8")
tabla4 <- head(cambios[, c("funcion", "nonIBD", "CD_change", "UC_change", "max_change")], top)
names(tabla4) <- c("Function", "NonIBD degree", "CD change", "UC change", "max change")
write.csv(tabla4, file.path(salida, "TABLA_4.csv"), row.names = FALSE, fileEncoding = "UTF-8")


# Generate exploratory distribution plots (14B creates the final manuscript plots).
for (formato in c("pdf", "png")) {
  archivo_figura <- file.path(salida, paste0("FIG_7_grado", ".", formato))
  if (formato == "pdf") pdf(archivo_figura, width = 10, height = 5)
  if (formato == "png") png(archivo_figura, width = 10, height = 5, units = "in", res = dpi)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  for (tipo in c("micro", "go")) {
    datos <- distribucion_grado[distribucion_grado$tipo == tipo & distribucion_grado$grado > 0, ]
    titulo <- if (tipo == "micro") "Microorganisms" else "Functions"
    if (nrow(datos) > 0) {
      plot(datos$grado, datos$Pk, type = "n", log = "xy", xlim = c(min(datos$grado) / 1.2, max(datos$grado) * 1.2), ylim = c(min(datos$Pk) / 1.2, max(datos$Pk) * 1.2), xlab = "Degree (k)", ylab = "P(k)", main = titulo)
      for (diagnostico in diagnosticos) {
        d <- datos[datos$diagnostico == diagnostico, ]
        d <- d[order(d$grado), ]
        lines(d$grado, d$Pk, col = adjustcolor(colores[diagnostico], alpha.f = alpha_lineas), lwd = 1.3)
        points(d$grado, d$Pk, col = colores[diagnostico], pch = 19, cex = 0.7)
      }
      legend("topright", legend = diagnosticos, col = colores[diagnosticos], pch = 19, lty = 1, lwd = 1.3, bty = "n")
    } else {
      plot.new()
      title(main = titulo)
    }
  }
  dev.off()
}
for (formato in c("pdf", "png")) {
  archivo_figura <- file.path(salida, paste0("FIG_8_redundancia", ".", formato))
  if (formato == "pdf") pdf(archivo_figura, width = 10, height = 5)
  if (formato == "png") png(archivo_figura, width = 10, height = 5, units = "in", res = dpi)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  for (tipo in c("micro", "go")) {
    datos <- distribucion_redundancia[distribucion_redundancia$tipo == tipo, ]
    titulo <- if (tipo == "micro") "Microorganisms" else "Functions"
    if (nrow(datos) > 0) {
      plot(datos$redundancia, datos$densidad, type = "n", xlim = c(0, 1), ylim = c(0, max(datos$densidad) * 1.1), xlab = "Redundancy (Latapy)", ylab = "Density", main = titulo)
      for (diagnostico in diagnosticos) {
        d <- datos[datos$diagnostico == diagnostico, ]
        d <- d[order(d$redundancia), ]
        lines(d$redundancia, d$densidad, col = adjustcolor(colores[diagnostico], alpha.f = alpha_lineas), lwd = 1.3)
        points(d$redundancia, d$densidad, col = colores[diagnostico], pch = 19, cex = 0.8)
      }
      legend("topright", legend = diagnosticos, col = colores[diagnosticos], pch = 19, lty = 1, lwd = 1.3, bty = "n")
    } else {
      plot.new()
      title(main = titulo)
    }
  }
  dev.off()
}
