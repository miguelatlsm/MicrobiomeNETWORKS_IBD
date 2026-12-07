# LORE 08 | Network Metrics
# Build undirected bipartite reference and consensus graphs; compute node degrees, global metrics and exploratory plots.
# Input: 06 full edges and 07 consensus/stability.
# Output: results/08_recto_tablas_figuras: GraphML, metrics, degree tables and plots.
# Run from the R_pipeline directory. Original internal file and column names are retained.

library(igraph)


# Set input paths and graphical parameters.
diagnosticos <- c("nonIBD", "UC", "CD")
colores <- c(nonIBD = "#496B86", UC = "#C68A3A", CD = "#8B5A88")
simbolos <- c(nonIBD = 16, UC = 17, CD = 15)
entrada_MI <- "results/06_recto_MI"
entrada_estabilidad <- "results/07_recto_estabilidad"
salida <- "results/08_recto_tablas_figuras"
dir.create(salida, recursive = TRUE, showWarnings = FALSE)
etiquetar_micro_pequenos <- TRUE
top_micro_completa <- 6L
escala_principal <- 2.40
escala_secundarios <- 0.23
iteraciones_consenso <- 850L
iteraciones_completa <- 300L


# Build full and consensus networks and calculate metrics.
metricas <- data.frame()
nodos <- data.frame(diagnostico = character(), red = character(), nodo = character(), tipo = character(), grado = integer())
distribucion <- data.frame()
redes <- c("completa", "consenso")
for (diagnostico in diagnosticos) {
  completa <- read.csv(file.path(entrada_MI, diagnostico, "completa", "por_corrida", "aristas_0000.csv"))
  consenso <- read.csv(file.path(entrada_estabilidad, paste0("7_aristas_consenso_", diagnostico, ".csv")))
  for (tipo_red in redes) {
    a <- if (tipo_red == "completa") completa else consenso
    if (nrow(a) == 0) {
      metricas <- rbind(metricas, data.frame(diagnostico = diagnostico, red = tipo_red,
        aristas = 0L, nodos = 0L, microorganismos = 0L, genes = 0L,
        componentes = 0L, mayor_componente = 0L, grado_medio_micro = NA_real_,
        grado_medio_genes = NA_real_))
      write_graph(make_empty_graph(), file.path(salida, paste0("8_red_", tipo_red, "_", diagnostico, ".graphml")), format = "graphml")
      next
    }
    g <- graph_from_data_frame(a, directed = FALSE)
    k <- degree(g)
    micro <- startsWith(V(g)$name, "micro__")
    componentes <- components(g)
    metricas <- rbind(metricas, data.frame(diagnostico = diagnostico, red = tipo_red,
      aristas = ecount(g), nodos = vcount(g), microorganismos = sum(micro),
      genes = sum(!micro), componentes = componentes$no,
      mayor_componente = max(componentes$csize),
      grado_medio_micro = mean(k[micro]), grado_medio_genes = mean(k[!micro])))
    nodos <- rbind(nodos, data.frame(diagnostico = diagnostico, red = tipo_red,
      nodo = V(g)$name, tipo = ifelse(micro, "micro", "tx"), grado = as.integer(k)))
    for (grupo in c("micro", "tx")) {
      z <- if (grupo == "micro") k[micro] else k[!micro]
      tab <- table(z)
      distribucion <- rbind(distribucion, data.frame(diagnostico = diagnostico,
        red = tipo_red, tipo = grupo, grado = as.integer(names(tab)),
        Pk = as.numeric(tab) / sum(tab)))
    }
    write_graph(g, file.path(salida, paste0("8_red_", tipo_red, "_", diagnostico, ".graphml")), format = "graphml")
    if (tipo_red == "consenso") {
      dib <- g
      memb <- components(dib)$membership
      tam <- components(dib)$csize
      grande <- which.max(tam)
      indices <- which(memb == grande)
      principal <- induced_subgraph(dib, indices)
      set.seed(2026)
      p <- layout_with_fr(principal, niter = iteraciones_consenso)
      p[, 1] <- if (diff(range(p[, 1])) > 0) (p[, 1] - min(p[, 1])) / diff(range(p[, 1])) else rep(0.5, nrow(p))
      p[, 2] <- if (diff(range(p[, 2])) > 0) (p[, 2] - min(p[, 2])) / diff(range(p[, 2])) else rep(0.5, nrow(p))
      posicion <- matrix(0, nrow = vcount(dib), ncol = 2)
      posicion[indices, 1] <- (p[, 1] - 0.5) * escala_principal
      posicion[indices, 2] <- (p[, 2] - 0.5) * escala_principal
      restantes <- setdiff(order(tam, decreasing = TRUE), grande)
      for (h in seq_along(restantes)) {
        indices <- which(memb == restantes[h])
        pequeno <- induced_subgraph(dib, indices)
        if (h <= 8) {
          anillo <- 1L
          lugar <- h
          total <- min(8L, length(restantes))
          radio <- 1.72
        } else if (h <= 18) {
          anillo <- 2L
          lugar <- h - 8L
          total <- min(10L, length(restantes) - 8L)
          radio <- 2.16
        } else {
          anillo <- 3L
          lugar <- h - 18L
          total <- length(restantes) - 18L
          radio <- 2.62
        }
        angulo <- 2 * pi * (lugar - 1) / total + (anillo - 1) * 0.24
        centro_x <- radio * cos(angulo)
        centro_y <- radio * sin(angulo)
        if (length(indices) > 1) {
          set.seed(2026 + h)
          q <- layout_with_fr(pequeno, niter = 220)
          q[, 1] <- if (diff(range(q[, 1])) > 0) (q[, 1] - min(q[, 1])) / diff(range(q[, 1])) else rep(0.5, nrow(q))
          q[, 2] <- if (diff(range(q[, 2])) > 0) (q[, 2] - min(q[, 2])) / diff(range(q[, 2])) else rep(0.5, nrow(q))
        } else {
          q <- matrix(c(0.5, 0.5), nrow = 1)
        }
        escala <- min(escala_secundarios, 0.10 + 0.025 * sqrt(length(indices)))
        posicion[indices, 1] <- centro_x + (q[, 1] - 0.5) * escala
        posicion[indices, 2] <- centro_y + (q[, 2] - 0.5) * escala
      }
    } else {
      dib <- induced_subgraph(g, which(componentes$membership == which.max(componentes$csize)))
      set.seed(2026)
      posicion <- layout_with_fr(dib, niter = iteraciones_completa)
    }
    es_micro <- startsWith(V(dib)$name, "micro__")
    grados <- degree(dib)
    etiquetas <- rep(NA_character_, vcount(dib))
    if (tipo_red == "consenso" && etiquetar_micro_pequenos) {
      secundarios <- which(es_micro & memb != grande)
      etiquetas[secundarios] <- sub("^.*;[[:space:]]*", "", V(dib)$name[secundarios])
      etiquetas[secundarios] <- sub("^micro__", "", etiquetas[secundarios])
      etiquetas[secundarios] <- sub("^__", "", etiquetas[secundarios])
    }
    tamanos <- if (tipo_red == "consenso") {
      ifelse(es_micro, 5.2, ifelse(memb == grande, 2.0, 1.35))
    } else {
      ifelse(es_micro, 3.1, 0.9)
    }
    color_nodo <- ifelse(es_micro, "#009E73", "#B3BCC8")
    color_arista <- if (tipo_red == "consenso") adjustcolor("#64748B", alpha.f = 0.36) else adjustcolor("#64748B", alpha.f = 0.07)
    ancho_arista <- if (tipo_red == "consenso") 0.55 else 0.18
    for (formato in c("pdf", "png")) {
      archivo <- file.path(salida, paste0("FIG_8_", tipo_red, "_", diagnostico, ".", formato))
      if (formato == "pdf") pdf(archivo, width = 12, height = 8)
      if (formato == "png") png(archivo, width = 2400, height = 1600, res = 200)
      par(mar = c(1, 1, 4, 1))
      if (tipo_red == "consenso") {
        plot(dib, layout = posicion, rescale = FALSE, xlim = c(-2.95, 2.95), ylim = c(-2.95, 2.95),
          vertex.size = tamanos, vertex.color = color_nodo, vertex.frame.color = NA,
          vertex.label = etiquetas, vertex.label.cex = 0.44, vertex.label.color = "#263445",
          edge.color = color_arista, edge.width = ancho_arista,
          main = paste("Rectum", diagnostico, "consenso"))
      } else {
        plot(dib, layout = posicion, vertex.size = tamanos, vertex.color = color_nodo,
          vertex.frame.color = NA, vertex.label = NA,
          edge.color = color_arista, edge.width = ancho_arista,
          main = paste("Rectum", diagnostico, "completa"))
      }
      legend("topleft", legend = c("Microorganismos", "Genes"),
        col = c("#009E73", "#B3BCC8"), pch = 16, pt.cex = c(1.4, 0.85), bty = "n", cex = 0.8)
      dev.off()
    }
    if (tipo_red == "completa" && top_micro_completa > 0) {
      candidatos <- which(micro)
      mejores <- head(candidatos[order(k[candidatos], decreasing = TRUE)], top_micro_completa)
      vecinos <- unique(unlist(adjacent_vertices(g, mejores), use.names = FALSE))
      subred <- induced_subgraph(g, unique(c(mejores, vecinos)))
      set.seed(2026)
      q <- layout_with_fr(subred, niter = 600)
      destacados <- V(subred)$name %in% V(g)$name[mejores]
      nombres <- rep(NA_character_, vcount(subred))
      nombres[destacados] <- sub("^.*;[[:space:]]*", "", V(subred)$name[destacados])
      nombres[destacados] <- sub("^micro__", "", nombres[destacados])
      nombres[destacados] <- sub("^__", "", nombres[destacados])
      for (formato in c("pdf", "png")) {
        archivo <- file.path(salida, paste0("FIG_8_subred_top_micro_", diagnostico, ".", formato))
        if (formato == "pdf") pdf(archivo, width = 11, height = 8)
        if (formato == "png") png(archivo, width = 2200, height = 1600, res = 200)
        par(mar = c(1, 1, 4, 1))
        plot(subred, layout = q, vertex.size = ifelse(destacados, 7, 1.8),
          vertex.color = ifelse(destacados, "#009E73", "#B3BCC8"), vertex.frame.color = NA,
          vertex.label = nombres, vertex.label.cex = 0.65, vertex.label.color = "#263445",
          edge.color = adjustcolor("#64748B", alpha.f = 0.18), edge.width = 0.35,
          main = paste("Rectum", diagnostico, "- subred de microorganismos destacados"))
        dev.off()
      }
    }
  }
}


# Export structural tables and microbial degree changes.
write.csv(metricas, file.path(salida, "8_tabla_1_metricas_redes.csv"), row.names = FALSE)
write.csv(nodos, file.path(salida, "8_nodos_grados.csv"), row.names = FALSE)
write.csv(distribucion, file.path(salida, "8_distribucion_grados.csv"), row.names = FALSE)
tabla2 <- data.frame(microorganismo = unique(nodos$nodo[nodos$tipo == "micro" & nodos$red == "consenso"]))
for (diagnostico in diagnosticos) {
  z <- nodos[nodos$diagnostico == diagnostico & nodos$red == "consenso" & nodos$tipo == "micro", c("nodo", "grado")]
  names(z) <- c("microorganismo", paste0("grado_", diagnostico))
  tabla2 <- merge(tabla2, z, by = "microorganismo", all = TRUE)
}
for (c in paste0("grado_", diagnosticos)) tabla2[[c]][is.na(tabla2[[c]])] <- 0L
tabla2$diferencia_CD <- tabla2$grado_CD - tabla2$grado_nonIBD
tabla2$diferencia_UC <- tabla2$grado_UC - tabla2$grado_nonIBD
tabla2 <- tabla2[order(-pmax(abs(tabla2$diferencia_CD), abs(tabla2$diferencia_UC))), ]
write.csv(tabla2, file.path(salida, "8_tabla_2_cambios_grado.csv"), row.names = FALSE)
write.csv(head(tabla2, 25), file.path(salida, "8_tabla_2_top25.csv"), row.names = FALSE)


# Exploratory Jaccard plot (08A produces the final Figure S1).
comparaciones <- read.csv(file.path(entrada_estabilidad, "7_comparaciones.csv"))
for (formato in c("pdf", "png")) {
  archivo <- file.path(salida, paste0("FIG_8_Jaccard.", formato))
  if (formato == "pdf") pdf(archivo, width = 9, height = 6)
  if (formato == "png") png(archivo, width = 1800, height = 1200, res = 200)
  boxplot(jaccard_pct ~ diagnostico, comparaciones, col = "#E4E8ED",
    border = "#526376", ylab = "Jaccard (%)", xlab = "Diagnostico",
    main = "Recto: red completa frente a submuestras")
  dev.off()
}


# Plot degree distributions.
for (tipo_red in redes) {
  for (formato in c("pdf", "png")) {
    archivo <- file.path(salida, paste0("FIG_8_grado_", tipo_red, ".", formato))
    if (formato == "pdf") pdf(archivo, width = 11, height = 5)
    if (formato == "png") png(archivo, width = 2200, height = 1000, res = 200)
    par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.3, 1))
    for (grupo in c("micro", "tx")) {
      x <- distribucion[distribucion$tipo == grupo & distribucion$red == tipo_red, ]
      if (!nrow(x)) { plot.new(); next }
      x <- x[x$grado > 0 & x$Pk > 0, ]
      plot(NA, xlim = range(x$grado), ylim = range(x$Pk), log = "xy",
        xlab = "Grado (k)", ylab = "P(k)", main = if (grupo == "micro") "Microorganismos" else "Genes")
      for (diagnostico in diagnosticos) {
        z <- x[x$diagnostico == diagnostico, ]
        z <- z[order(z$grado), ]
        if (nrow(z) > 1) {
          for (i in 2:nrow(z)) {
            if (z$grado[i] == z$grado[i - 1] + 1) {
              segments(z$grado[i - 1], z$Pk[i - 1], z$grado[i], z$Pk[i],
                col = adjustcolor(colores[diagnostico], alpha.f = 0.62), lwd = 1.25)
            }
          }
        }
        points(z$grado, z$Pk, col = colores[diagnostico], pch = simbolos[diagnostico], cex = 0.75)
      }
      legend("topright", legend = diagnosticos, col = colores[diagnosticos],
        pch = simbolos[diagnosticos], pt.cex = 1, bty = "n", cex = 0.85)
    }
    dev.off()
  }
}


# Plot recurrence histograms.
for (rango in c("completa", "alta")) {
  for (formato in c("pdf", "png")) {
    archivo <- file.path(salida, paste0("FIG_8_recurrencia_", rango, ".", formato))
    if (formato == "pdf") pdf(archivo, width = 11, height = 8)
    if (formato == "png") png(archivo, width = 2200, height = 1600, res = 200)
    par(mfrow = c(3, 1), mar = c(4, 5, 2.5, 1))
    for (diagnostico in diagnosticos) {
      z <- read.csv(file.path(entrada_estabilidad, paste0("7_aristas_recurrencia_", diagnostico, ".csv")))
      valores <- z$recurrencia_pct
      if (rango == "alta") valores <- valores[valores >= 60]
      cortes <- if (rango == "alta") seq(60, 100, by = 5) else seq(0, 100, by = 5)
      hist(valores, breaks = cortes, col = colores[diagnostico], border = "white",
        xlim = range(cortes), main = diagnostico, xlab = "Recurrencia (%)",
        ylab = "Asociaciones")
      if (rango == "alta") abline(v = 70, lty = 2, col = "#334155", lwd = 1.2)
    }
    dev.off()
  }
}
