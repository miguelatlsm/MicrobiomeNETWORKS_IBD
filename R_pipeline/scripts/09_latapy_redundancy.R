# LORE 09 | Latapy Redundancy
# Calculate Latapy redundancy for nodes of degree at least two; leave undefined values as NA.
# Input: 08 reference and consensus GraphML.
# Output: results/09_recto_redundancia: node redundancy and exploratory distributions.
# Run from the R_pipeline directory. Original internal file and column names are retained.


# Set graph inputs and output location.
library(igraph)
diagnosticos <- c("nonIBD", "UC", "CD")
tipos_red <- c("completa", "consenso")
colores <- c(nonIBD = "#496B86", UC = "#C68A3A", CD = "#8B5A88")
entrada <- "results/08_recto_tablas_figuras"
salida <- "results/09_recto_redundancia"
dir.create(salida, recursive = TRUE, showWarnings = FALSE)
nodos <- data.frame()
distribucion <- data.frame()


# Calculate node redundancy for each graph and diagnosis.
for (tipo_red in tipos_red) {
  for (diagnostico in diagnosticos) {
    archivo <- file.path(entrada, paste0("8_red_", tipo_red, "_", diagnostico, ".graphml"))
    red <- read_graph(archivo, format = "graphml")
    if (vcount(red) == 0) next
    grados <- degree(red)
    vecinos <- lapply(as_adj_list(red, mode = "all"), as.integer)
    redundancia <- rep(NA_real_, vcount(red))

# For each node, count neighbor pairs sharing at least one additional neighbor.
    for (i in which(grados >= 2)) {
      pares <- combn(vecinos[[i]], 2)
      redundantes <- 0L
      for (j in seq_len(ncol(pares))) {
        v1 <- vecinos[[pares[1, j]]]
        v2 <- vecinos[[pares[2, j]]]
        if (length(intersect(v1, v2)) > 1) redundantes <- redundantes + 1L
      }
      redundancia[i] <- redundantes / ncol(pares)
    }
    tipo <- ifelse(startsWith(V(red)$name, "micro__"), "micro", "tx")
    nodos <- rbind(nodos, data.frame(diagnostico = diagnostico, red = tipo_red,
      nodo = V(red)$name, tipo = tipo, grado = grados, redundancia_latapy = redundancia))

# Calculate exploratory frequency distributions using rounded values.
    for (grupo in c("micro", "tx")) {
      v <- redundancia[tipo == grupo]
      v <- v[is.finite(v)]
      if (!length(v)) next
      tab <- table(round(v, 2))
      distribucion <- rbind(distribucion, data.frame(diagnostico = diagnostico,
        red = tipo_red, tipo = grupo, redundancia = as.numeric(names(tab)),
        P = as.numeric(tab) / sum(tab)))
    }
  }
}

# Export node-level values and exploratory plots.
write.csv(nodos, file.path(salida, "9_redundancia_por_nodo.csv"), row.names = FALSE)
write.csv(distribucion, file.path(salida, "9_distribucion_redundancia.csv"), row.names = FALSE)

for (tipo_red in tipos_red) {
  for (formato in c("pdf", "png")) {
    archivo <- file.path(salida, paste0("FIG_9_redundancia_", tipo_red, ".", formato))
    if (formato == "pdf") pdf(archivo, width = 11, height = 5)
    if (formato == "png") png(archivo, width = 2200, height = 1000, res = 200)
    par(mfrow = c(1, 2))
    for (grupo in c("micro", "tx")) {
      x <- distribucion[distribucion$red == tipo_red & distribucion$tipo == grupo, ]
      if (!nrow(x)) { plot.new(); next }
      plot(NA, xlim = c(0, 1), ylim = c(0, max(x$P) * 1.1),
           xlab = "Latapy redundancy", ylab = "Relative frequency", main = grupo)
      for (diagnostico in diagnosticos) {
        z <- x[x$diagnostico == diagnostico, ]
        z <- z[order(z$redundancia), ]
        if (nrow(z)) lines(z$redundancia, z$P, col = colores[diagnostico], lwd = 2)
      }
      legend("topright", legend = diagnosticos, col = colores, lty = 1, bty = "n")
    }
    dev.off()
  }
}
