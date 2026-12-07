# LORE 10C | Null Model Comparison
# Compare observed consensus edges with corresponding null MI and recurrence, and build null consensus networks using the same recurrence threshold. Z scores are descriptive.
# Input: 06 observed full MI matrices, 07 consensus and 10B outputs.
# Output: results/10_recto_modelo_nulo: edge comparisons, null recurrence, summaries and graphs.
# Run from the R_pipeline directory. Original internal file and column names are retained.

library(igraph)


# Set input paths and recurrence threshold.
n_corridas <- 100L
umbral_recurrencia <- 70L
diagnosticos <- c("CD", "UC", "nonIBD")
entrada_06 <- "results/06_recto_MI"
entrada_07 <- "results/07_recto_estabilidad"
salida <- "results/10_recto_modelo_nulo"
colores <- c(CD = "#008B83", UC = "#B07E35", nonIBD = "#586E97")
resumen <- data.frame()


# Initialize candidate comparisons by diagnosis.
for (diagnostico in diagnosticos) {
  carpeta <- file.path(salida, diagnostico)
  obs <- read.csv(file.path(entrada_07,
                  paste0("7_aristas_consenso_", diagnostico, ".csv")),
                  stringsAsFactors = FALSE)
  claves <- paste(obs$from, obs$to, sep = "|#|")
  n <- nrow(obs)
  mi_obs <- matrix(NA_real_, nrow = n, ncol = n_corridas)
  mi_nula <- matrix(NA_real_, nrow = n, ncol = n_corridas)
  nula_presente <- matrix(FALSE, nrow = n, ncol = n_corridas)
  nulo_total <- integer(n_corridas)
  todas_claves_nulas <- vector("list", n_corridas)


# Extract observed and null MI across matched runs.
  for (r in seq_len(n_corridas)) {
    archivo_observado <- file.path(entrada_06, diagnostico, "submuestra",
                                 "mi_completa", sprintf("mi_%04d.rds", r))
    matriz <- readRDS(archivo_observado)
    i_micro <- match(obs$from, rownames(matriz))
    i_gen <- match(obs$to, colnames(matriz))
    validas <- which(!is.na(i_micro) & !is.na(i_gen))
    mi_obs[validas, r] <- matriz[cbind(i_micro[validas], i_gen[validas])]
    rm(matriz)

    archivo_mi_nula <- file.path(carpeta, "mi_candidatas_nulas", sprintf("mi_%04d.csv", r))
    valores <- read.csv(archivo_mi_nula, stringsAsFactors = FALSE)
    posicion <- match(claves, paste(valores$from, valores$to, sep = "|#|"))
    mi_nula[, r] <- valores$MI_nula[posicion]

    archivo_aristas <- file.path(carpeta, "aristas_nulas", sprintf("aristas_%04d.csv", r))
    aristas <- read.csv(archivo_aristas, stringsAsFactors = FALSE)
    nulo_total[r] <- nrow(aristas)
    claves_nulas <- paste(aristas$from, aristas$to, sep = "|#|")
    todas_claves_nulas[[r]] <- claves_nulas
    nula_presente[, r] <- claves %in% claves_nulas
  }


# Calculate recurrence differences, mean MI and descriptive Z scores.
  obs$recurrencia_nula_pct <- 100 * rowSums(nula_presente) / n_corridas
  obs$diferencia_recurrencia_pct <- obs$recurrencia_pct - obs$recurrencia_nula_pct
  obs$mi_observada_promedio <- rowMeans(mi_obs, na.rm = TRUE)
  obs$mi_observada_sd <- apply(mi_obs, 1, sd, na.rm = TRUE)
  obs$mi_nula_promedio <- rowMeans(mi_nula, na.rm = TRUE)
  obs$mi_nula_sd <- apply(mi_nula, 1, sd, na.rm = TRUE)
  obs$mi_observada_n <- rowSums(!is.na(mi_obs))
  obs$mi_nula_n <- rowSums(!is.na(mi_nula))
  obs$diferencia_mi <- obs$mi_observada_promedio - obs$mi_nula_promedio
  obs$Z_MI <- obs$diferencia_mi / obs$mi_nula_sd
  obs$Z_MI[!is.finite(obs$Z_MI)] <- NA_real_
  obs$mi_observada_promedio[is.nan(obs$mi_observada_promedio)] <- NA_real_
  obs$mi_nula_promedio[is.nan(obs$mi_nula_promedio)] <- NA_real_
  obs$diferencia_mi[is.nan(obs$diferencia_mi)] <- NA_real_
  obs$comparacion_favorable <- obs$diferencia_recurrencia_pct > 0 & obs$diferencia_mi > 0
  obs <- obs[order(-obs$diferencia_recurrencia_pct, -obs$Z_MI), ]
  write.csv(obs, file.path(carpeta, "10_comparacion_consenso_nulo.csv"), row.names = FALSE)


# Count null edge recurrence and construct the null consensus.
  frecuencias <- table(unlist(todas_claves_nulas, use.names = FALSE))
  recurrencia_nula <- data.frame(clave = names(frecuencias),
                                  repeticiones = as.integer(frecuencias),
                                  stringsAsFactors = FALSE)
  recurrencia_nula$recurrencia_pct <- 100 * recurrencia_nula$repeticiones / n_corridas
  partes <- strsplit(recurrencia_nula$clave, "|#|", fixed = TRUE)
  recurrencia_nula$from <- vapply(partes, `[`, character(1), 1)
  recurrencia_nula$to <- vapply(partes, `[`, character(1), 2)
  recurrencia_nula <- recurrencia_nula[, c("from", "to", "repeticiones", "recurrencia_pct")]
  write.csv(recurrencia_nula, file.path(carpeta, "10_recurrencia_nula_todas.csv"), row.names = FALSE)
  consenso_nulo <- recurrencia_nula[recurrencia_nula$recurrencia_pct >= umbral_recurrencia, ]
  write.csv(consenso_nulo, file.path(carpeta, "10_aristas_consenso_nulo.csv"), row.names = FALSE)
  if (nrow(consenso_nulo) > 0) {
    grafo <- igraph::graph_from_data_frame(consenso_nulo, directed = FALSE)
    igraph::write_graph(grafo, file.path(carpeta, "10_red_consenso_nulo.graphml"), format = "graphml")
  }


# Summarize the comparison by diagnosis.
  datos_resumen <- data.frame(
    diagnostico = diagnostico,
    redes_observadas = n_corridas,
    redes_nulas = n_corridas,
    aristas_consenso_observado = nrow(obs),
    aristas_consenso_nulo = nrow(consenso_nulo),
    aristas_compartidas_consensos = sum(claves %in% paste(consenso_nulo$from, consenso_nulo$to, sep = "|#|")),
    aristas_por_red_nula_promedio = mean(nulo_total),
    aristas_por_red_nula_sd = sd(nulo_total),
    recurrencia_observada_promedio = mean(obs$recurrencia_pct),
    recurrencia_observada_sd = sd(obs$recurrencia_pct),
    recurrencia_nula_candidatas_promedio = mean(obs$recurrencia_nula_pct),
    recurrencia_nula_candidatas_sd = sd(obs$recurrencia_nula_pct),
    MI_observada_promedio_candidatas = mean(obs$mi_observada_promedio, na.rm = TRUE),
    MI_observada_sd_entre_candidatas = sd(obs$mi_observada_promedio, na.rm = TRUE),
    MI_nula_promedio_candidatas = mean(obs$mi_nula_promedio, na.rm = TRUE),
    MI_nula_sd_entre_candidatas = sd(obs$mi_nula_promedio, na.rm = TRUE),
    Z_MI_mediana = median(obs$Z_MI, na.rm = TRUE),
    conexiones_con_recurrencia_y_MI_mayor = sum(obs$comparacion_favorable, na.rm = TRUE))
  resumen <- rbind(resumen, datos_resumen)


# Plot candidate recurrence and MI comparisons.
  png(file.path(carpeta, "FIG_10_recurrencia_observada_vs_nula.png"),
      width = 1800, height = 1600, res = 220)
  plot(obs$recurrencia_nula_pct, obs$recurrencia_pct, pch = 16,
       col = adjustcolor(colores[diagnostico], alpha.f = 0.30),
       xlim = c(0, 100), ylim = c(0, 100),
       xlab = "Null recurrence (%)", ylab = "Observed recurrence (%)",
       main = paste(diagnostico, "- consensus edges"))
  abline(a = 0, b = 1, col = "grey45", lty = 2)
  abline(h = umbral_recurrencia, col = "grey65", lty = 3)
  dev.off()

  png(file.path(carpeta, "FIG_10_MI_observada_vs_nula.png"),
      width = 1800, height = 1600, res = 220)
  plot(obs$mi_nula_promedio, obs$mi_observada_promedio, pch = 16,
       col = adjustcolor(colores[diagnostico], alpha.f = 0.30),
       xlab = "Mean null MI", ylab = "Mean observed MI",
       main = paste(diagnostico, "- consensus edges"))
  abline(a = 0, b = 1, col = "grey45", lty = 2)
  dev.off()
}


# Export the combined summary.
write.csv(resumen, file.path(salida, "10_resumen_comparacion.csv"), row.names = FALSE)


# Calculate structural metrics for both consensuses.
metricas <- data.frame()
nodos <- data.frame()
distribucion <- data.frame()
for (diagnostico in diagnosticos) {
  carpeta <- file.path(salida, diagnostico)
  for (tipo_red in c("observado", "nulo")) {
    archivo <- if (tipo_red == "observado") {
      file.path(entrada_07, paste0("7_aristas_consenso_", diagnostico, ".csv"))
    } else {
      file.path(carpeta, "10_aristas_consenso_nulo.csv")
    }
    aristas <- read.csv(archivo, stringsAsFactors = FALSE)
    if (nrow(aristas) == 0) {
      metricas <- rbind(metricas, data.frame(diagnostico = diagnostico, red = tipo_red,
        aristas = 0L, nodos = 0L, microorganismos = 0L, genes = 0L,
        componentes = 0L, mayor_componente = 0L,
        grado_medio_micro = NA_real_, grado_medio_genes = NA_real_))
      next
    }
    g <- igraph::graph_from_data_frame(aristas, directed = FALSE)
    grados <- igraph::degree(g)
    micro <- startsWith(igraph::V(g)$name, "micro__")
    componentes <- igraph::components(g)
    metricas <- rbind(metricas, data.frame(diagnostico = diagnostico, red = tipo_red,
      aristas = igraph::ecount(g), nodos = igraph::vcount(g),
      microorganismos = sum(micro), genes = sum(!micro),
      componentes = componentes$no, mayor_componente = max(componentes$csize),
      grado_medio_micro = mean(grados[micro]), grado_medio_genes = mean(grados[!micro])))
    nodos <- rbind(nodos, data.frame(diagnostico = diagnostico, red = tipo_red,
      nodo = igraph::V(g)$name, tipo = ifelse(micro, "micro", "tx"),
      grado = as.integer(grados)))
    for (tipo_nodo in c("micro", "tx")) {
      k <- if (tipo_nodo == "micro") grados[micro] else grados[!micro]
      if (!length(k)) next
      frecuencias <- table(k)
      distribucion <- rbind(distribucion, data.frame(diagnostico = diagnostico,
        red = tipo_red, tipo = tipo_nodo,
        grado = as.integer(names(frecuencias)),
        Pk = as.numeric(frecuencias) / sum(frecuencias)))
    }
  }
}
write.csv(metricas, file.path(salida, "10_tabla_metricas_consensos.csv"), row.names = FALSE)
write.csv(nodos, file.path(salida, "10_nodos_grados_consensos.csv"), row.names = FALSE)
write.csv(distribucion, file.path(salida, "10_distribucion_grados_consensos.csv"), row.names = FALSE)


# Compare microbial degrees.
microbios <- unique(nodos$nodo[nodos$tipo == "micro"])
tabla_grados <- data.frame(microorganismo = microbios)
for (diagnostico in diagnosticos) {
  for (tipo_red in c("observado", "nulo")) {
    z <- nodos[nodos$diagnostico == diagnostico & nodos$red == tipo_red &
                 nodos$tipo == "micro", c("nodo", "grado")]
    nombre_columna <- paste0("grado_", diagnostico, "_", tipo_red)
    names(z) <- c("microorganismo", nombre_columna)
    tabla_grados <- merge(tabla_grados, z, by = "microorganismo", all = TRUE)
  }
}
for (columna in names(tabla_grados)[-1]) tabla_grados[[columna]][is.na(tabla_grados[[columna]])] <- 0L
for (diagnostico in diagnosticos) {
  tabla_grados[[paste0("diferencia_", diagnostico)]] <-
    tabla_grados[[paste0("grado_", diagnostico, "_observado")]] -
    tabla_grados[[paste0("grado_", diagnostico, "_nulo")]]
}
if (nrow(tabla_grados) > 0) {
  mayor_diferencia <- apply(abs(tabla_grados[, paste0("diferencia_", diagnosticos), drop = FALSE]), 1, max)
  tabla_grados <- tabla_grados[order(-mayor_diferencia), ]
}
write.csv(tabla_grados, file.path(salida, "10_tabla_cambios_grado.csv"), row.names = FALSE)
write.csv(head(tabla_grados, 25), file.path(salida, "10_tabla_top25_grado.csv"), row.names = FALSE)


# Draw observed and null consensus graphs.
for (diagnostico in diagnosticos) {
  for (tipo_red in c("observado", "nulo")) {
    archivo <- if (tipo_red == "observado") {
      file.path(entrada_07, paste0("7_aristas_consenso_", diagnostico, ".csv"))
    } else {
      file.path(salida, diagnostico, "10_aristas_consenso_nulo.csv")
    }
    aristas <- read.csv(archivo, stringsAsFactors = FALSE)
    for (formato in c("pdf", "png")) {
      destino <- file.path(salida, paste0("FIG_10_consenso_", tipo_red, "_", diagnostico, ".", formato))
      if (formato == "pdf") pdf(destino, width = 12, height = 8)
      if (formato == "png") png(destino, width = 2400, height = 1600, res = 200)
      par(mar = c(1, 1, 4, 1))
      if (nrow(aristas) == 0) {
        plot.new()
        title(main = paste("Rectum", diagnostico, "- consenso", tipo_red))
        text(0.5, 0.5, "Sin aristas con recurrencia >= 70 %")
      } else {
        g <- igraph::graph_from_data_frame(aristas, directed = FALSE)
        componentes <- igraph::components(g)
        pertenencia <- componentes$membership
        principal <- which.max(componentes$csize)
        indices <- which(pertenencia == principal)
        mayor <- igraph::induced_subgraph(g, indices)
        set.seed(2026)
        pos_mayor <- igraph::layout_with_fr(mayor, niter = 850)
        for (eje in 1:2) {
          ancho <- diff(range(pos_mayor[, eje]))
          if (ancho > 0) pos_mayor[, eje] <- (pos_mayor[, eje] - min(pos_mayor[, eje])) / ancho
          else pos_mayor[, eje] <- 0.5
        }
        posicion <- matrix(0, nrow = igraph::vcount(g), ncol = 2)
        posicion[indices, ] <- (pos_mayor - 0.5) * 2.4
        secundarios <- setdiff(order(componentes$csize, decreasing = TRUE), principal)
        for (h in seq_along(secundarios)) {
          indices <- which(pertenencia == secundarios[h])
          subred <- igraph::induced_subgraph(g, indices)
          anillo <- if (h <= 8) 1 else if (h <= 18) 2 else 3
          lugar <- if (anillo == 1) h else if (anillo == 2) h - 8 else h - 18
          total <- if (anillo == 1) min(8, length(secundarios)) else
                   if (anillo == 2) min(10, length(secundarios) - 8) else length(secundarios) - 18
          radio <- c(1.72, 2.16, 2.62)[anillo]
          angulo <- 2 * pi * (lugar - 1) / total + (anillo - 1) * 0.24
          centro <- c(radio * cos(angulo), radio * sin(angulo))
          if (length(indices) > 1) {
            set.seed(2026 + h)
            q <- igraph::layout_with_fr(subred, niter = 220)
            for (eje in 1:2) {
              ancho <- diff(range(q[, eje]))
              if (ancho > 0) q[, eje] <- (q[, eje] - min(q[, eje])) / ancho
              else q[, eje] <- 0.5
            }
          } else q <- matrix(c(0.5, 0.5), nrow = 1)
          escala <- min(0.23, 0.10 + 0.025 * sqrt(length(indices)))
          posicion[indices, 1] <- centro[1] + (q[, 1] - 0.5) * escala
          posicion[indices, 2] <- centro[2] + (q[, 2] - 0.5) * escala
        }
        es_micro <- startsWith(igraph::V(g)$name, "micro__")
        etiquetas <- rep(NA_character_, igraph::vcount(g))
        pequenos <- which(es_micro & pertenencia != principal)
        etiquetas[pequenos] <- sub("^.*;[[:space:]]*", "", igraph::V(g)$name[pequenos])
        etiquetas[pequenos] <- sub("^micro__", "", etiquetas[pequenos])
        etiquetas[pequenos] <- sub("^__", "", etiquetas[pequenos])
        plot(g, layout = posicion, rescale = FALSE, xlim = c(-2.95, 2.95), ylim = c(-2.95, 2.95),
          vertex.size = ifelse(es_micro, 5.2, ifelse(pertenencia == principal, 2.0, 1.35)),
          vertex.color = ifelse(es_micro, "#009E73", "#B3BCC8"),
          vertex.frame.color = NA, vertex.label = etiquetas, vertex.label.cex = 0.44,
          vertex.label.color = "#263445", edge.width = 0.55,
          edge.color = adjustcolor("#64748B", alpha.f = 0.36),
          main = paste("Rectum", diagnostico, "- consenso", tipo_red))
        legend("topleft", legend = c("Microorganismos", "Genes"),
          col = c("#009E73", "#B3BCC8"), pch = 16, bty = "n", cex = 0.8)
      }
      dev.off()
    }
  }
}


# Plot degree distributions.
simbolos <- c(CD = 15, UC = 17, nonIBD = 16)
for (tipo_red in c("observado", "nulo")) {
  for (formato in c("pdf", "png")) {
    archivo <- file.path(salida, paste0("FIG_10_grado_", tipo_red, ".", formato))
    if (formato == "pdf") pdf(archivo, width = 11, height = 5)
    if (formato == "png") png(archivo, width = 2200, height = 1000, res = 200)
    par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.3, 1))
    for (tipo_nodo in c("micro", "tx")) {
      x <- distribucion[distribucion$red == tipo_red & distribucion$tipo == tipo_nodo, ]
      if (nrow(x) == 0) {
        plot.new()
        title(main = if (tipo_nodo == "micro") "Microorganismos" else "Genes")
        text(0.5, 0.5, "Sin conexiones")
        next
      }
      plot(NA, xlim = range(x$grado) * c(0.95, 1.05), ylim = range(x$Pk) * c(0.75, 1.25),
        log = "xy", xlab = "Grado (k)", ylab = "P(k)",
        main = if (tipo_nodo == "micro") "Microorganismos" else "Genes")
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
        pch = simbolos[diagnosticos], bty = "n", cex = 0.85)
    }
    dev.off()
  }
}


# Plot recurrence histograms.
for (tipo_red in c("observado", "nulo")) {
  for (rango in c("completa", "alta")) {
    for (formato in c("pdf", "png")) {
      archivo <- file.path(salida, paste0("FIG_10_recurrencia_", tipo_red, "_", rango, ".", formato))
      if (formato == "pdf") pdf(archivo, width = 11, height = 8)
      if (formato == "png") png(archivo, width = 2200, height = 1600, res = 200)
      par(mfrow = c(3, 1), mar = c(4, 5, 2.5, 1))
      for (diagnostico in diagnosticos) {
        archivo_datos <- if (tipo_red == "observado") {
          file.path(entrada_07, paste0("7_aristas_recurrencia_", diagnostico, ".csv"))
        } else {
          file.path(salida, diagnostico, "10_recurrencia_nula_todas.csv")
        }
        z <- read.csv(archivo_datos)
        valores <- z$recurrencia_pct
        cortes <- if (rango == "alta") seq(60, 100, 5) else seq(0, 100, 5)
        valores <- valores[valores >= min(cortes)]
        hist(valores, breaks = cortes, col = colores[diagnostico],
          border = "white", xlim = range(cortes), main = diagnostico,
          xlab = "Recurrencia (%)", ylab = "Asociaciones")
        if (rango == "alta") abline(v = umbral_recurrencia, lty = 2, col = "#334155")
      }
      dev.off()
    }
  }
}
