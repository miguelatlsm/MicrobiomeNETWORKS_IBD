# LORE 10D | Null Model Summary
# Summarize recurrent associations, node degrees and observed versus null MI and recurrence. Produce the final Figure 2 panels.
# Input: 10C comparisons and 07 consensus.
# Output: results/10D_resumen_final: master tables and figures.
# Run from the R_pipeline directory. Original internal file and column names are retained.


# Set paths and parameters.

library(igraph)

diagnosticos <- c("CD", "UC", "nonIBD")
entrada_10 <- "results/10_recto_modelo_nulo"
entrada_07 <- "results/07_recto_estabilidad"
salida <- "results/10D_resumen_final"
min_recurrencia <- 70
etiquetar_componentes_pequenos <- TRUE
colores <- c(CD = "#007F79", UC = "#A56B26", nonIBD = "#536F9C")
simbolos <- c(CD = 15, UC = 17, nonIBD = 16)
dir.create(salida, recursive = TRUE, showWarnings = FALSE)


# Initialize combined result tables.
todas_aristas <- data.frame()
todos_nodos <- data.frame()
todos_resumen <- data.frame()
todos_microorganismos <- data.frame()
todos_genes <- data.frame()


# Read the observed consensus comparisons.
for (diagnostico in diagnosticos) {
  archivo <- file.path(entrada_10, diagnostico, "10_comparacion_consenso_nulo.csv")
  aristas <- read.csv(archivo, stringsAsFactors = FALSE, check.names = FALSE)
  aristas <- aristas[aristas$recurrencia_pct >= min_recurrencia, , drop = FALSE]
  aristas$diagnostico <- diagnostico
  aristas$microorganismo <- sub("^.*;[[:space:]]*", "", aristas$from)
  aristas$microorganismo <- sub("^micro__", "", aristas$microorganismo)
  aristas$microorganismo <- sub("^__", "", aristas$microorganismo)
  aristas$gen <- sub("^tx__", "", aristas$to)
  aristas$porcentaje_aparicion_nulo <- aristas$recurrencia_nula_pct
  aristas$porcentaje_aparicion_observado <- aristas$recurrencia_pct


# Build graphs and annotate edge endpoints with node degree.
  grafo <- igraph::graph_from_data_frame(aristas[, c("from", "to"), drop = FALSE],
                                          directed = FALSE)
  grados <- igraph::degree(grafo)
  aristas$grado_microorganismo <- as.integer(grados[match(aristas$from, names(grados))])
  aristas$grado_gen <- as.integer(grados[match(aristas$to, names(grados))])
  aristas <- aristas[order(-aristas$recurrencia_pct, -aristas$Z_MI), , drop = FALSE]
  columnas <- c("diagnostico", "microorganismo", "gen", "from", "to",
                "grado_microorganismo", "grado_gen", "recurrencia_pct",
                "recurrencia_nula_pct", "diferencia_recurrencia_pct",
                "mi_observada_promedio", "mi_observada_sd",
                "mi_nula_promedio", "mi_nula_sd", "diferencia_mi", "Z_MI",
                "MI_mediana_si_seleccionada", "mi_observada_n", "mi_nula_n",
                "repeticiones", "en_completa", "comparacion_favorable")
  aristas <- aristas[, columnas, drop = FALSE]
  write.csv(aristas, file.path(salida, paste0("10D_aristas_finales_", diagnostico, ".csv")), row.names = FALSE)
  todas_aristas <- rbind(todas_aristas, aristas)


# Export node degrees.
  nombres <- igraph::V(grafo)$name
  tipos <- ifelse(startsWith(nombres, "micro__"), "microorganismo", "gen")
  nombres_breves <- ifelse(tipos == "microorganismo",
                           sub("^__", "", sub("^.*;[[:space:]]*", "", nombres)),
                           sub("^tx__", "", nombres))
  nombres_breves <- sub("^micro__", "", nombres_breves)
  nodos <- data.frame(diagnostico = diagnostico, tipo = tipos,
                      nodo = nombres, nombre = nombres_breves,
                      grado = as.integer(grados), stringsAsFactors = FALSE)
  write.csv(nodos, file.path(salida, paste0("10D_grados_nodos_", diagnostico, ".csv")), row.names = FALSE)
  todos_nodos <- rbind(todos_nodos, nodos)


# Summarize edges by microorganism.
  micros <- unique(aristas$from)
  micro_tabla <- data.frame()
  for (micro in micros) {
    x <- aristas[aristas$from == micro, , drop = FALSE]
    micro_tabla <- rbind(micro_tabla, data.frame(
      diagnostico = diagnostico,
      microorganismo = x$microorganismo[1],
      id_microorganismo = micro,
      grado = nrow(x),
      recurrencia_observada_media = mean(x$recurrencia_pct),
      recurrencia_nula_media = mean(x$recurrencia_nula_pct),
      MI_observada_media_aristas = mean(x$mi_observada_promedio, na.rm = TRUE),
      MI_nula_media_aristas = mean(x$mi_nula_promedio, na.rm = TRUE),
      Z_MI_mediana_aristas = median(x$Z_MI, na.rm = TRUE)))
  }
  micro_tabla <- micro_tabla[order(-micro_tabla$grado), , drop = FALSE]
  write.csv(micro_tabla, file.path(salida, paste0("10D_microorganismos_", diagnostico, ".csv")), row.names = FALSE)
  todos_microorganismos <- rbind(todos_microorganismos, micro_tabla)


# Summarize edges by host gene.
  genes <- unique(aristas$to)
  gen_tabla <- data.frame()
  for (gen in genes) {
    x <- aristas[aristas$to == gen, , drop = FALSE]
    gen_tabla <- rbind(gen_tabla, data.frame(
      diagnostico = diagnostico,
      gen = x$gen[1], id_gen = gen, grado = nrow(x),
      recurrencia_observada_media = mean(x$recurrencia_pct),
      recurrencia_nula_media = mean(x$recurrencia_nula_pct),
      MI_observada_media_aristas = mean(x$mi_observada_promedio, na.rm = TRUE),
      MI_nula_media_aristas = mean(x$mi_nula_promedio, na.rm = TRUE),
      Z_MI_mediana_aristas = median(x$Z_MI, na.rm = TRUE)))
  }
  gen_tabla <- gen_tabla[order(-gen_tabla$grado), , drop = FALSE]
  write.csv(gen_tabla, file.path(salida, paste0("10D_genes_", diagnostico, ".csv")), row.names = FALSE)
  todos_genes <- rbind(todos_genes, gen_tabla)


# Calculate descriptive network and edge statistics.
  comp <- igraph::components(grafo)
  resumen <- data.frame(
    diagnostico = diagnostico,
    percentil_MI = 99.5,
    recurrencia_minima_pct = min_recurrencia,
    aristas = nrow(aristas),
    microorganismos = length(micros),
    genes = length(genes),
    nodos = igraph::vcount(grafo),
    componentes = comp$no,
    mayor_componente = max(comp$csize),
    grado_medio_microorganismos = mean(as.integer(grados[startsWith(names(grados), "micro__")])),
    grado_medio_genes = mean(as.integer(grados[startsWith(names(grados), "tx__")])),
    recurrencia_observada_media = mean(aristas$recurrencia_pct),
    recurrencia_observada_sd_entre_aristas = sd(aristas$recurrencia_pct),
    recurrencia_nula_media = mean(aristas$recurrencia_nula_pct),
    recurrencia_nula_sd_entre_aristas = sd(aristas$recurrencia_nula_pct),
    MI_observada_media_entre_aristas = mean(aristas$mi_observada_promedio),
    MI_observada_sd_entre_aristas = sd(aristas$mi_observada_promedio),
    MI_nula_media_entre_aristas = mean(aristas$mi_nula_promedio),
    MI_nula_sd_entre_aristas = sd(aristas$mi_nula_promedio),
    Z_MI_mediana_entre_aristas = median(aristas$Z_MI),
    Z_MI_minima = min(aristas$Z_MI),
    Z_MI_maxima = max(aristas$Z_MI),
    max_recurrencia_nula = max(aristas$recurrencia_nula_pct),
    n_aristas_comparacion_favorable = sum(aristas$comparacion_favorable, na.rm = TRUE))
  todos_resumen <- rbind(todos_resumen, resumen)
}


# Export combined tables and top-ranked summaries.
write.csv(todas_aristas, file.path(salida, "10D_tabla_maestra_aristas.csv"), row.names = FALSE)
write.csv(todos_nodos, file.path(salida, "10D_tabla_maestra_nodos_grados.csv"), row.names = FALSE)
write.csv(todos_microorganismos, file.path(salida, "10D_tabla_microorganismos.csv"), row.names = FALSE)
write.csv(todos_genes, file.path(salida, "10D_tabla_genes.csv"), row.names = FALSE)
write.csv(todos_resumen, file.path(salida, "10D_tabla_1_resumen_final.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(split(todos_microorganismos, todos_microorganismos$diagnostico), head, 25)),
          file.path(salida, "10D_top25_microorganismos.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(split(todos_genes, todos_genes$diagnostico), head, 25)),
          file.path(salida, "10D_top25_genes.csv"), row.names = FALSE)


# Plot network size.
for (formato in c("pdf", "png")) {
  archivo <- file.path(salida, paste0("FIG_10D_1_tamano_consensos.", formato))
  if (formato == "pdf") pdf(archivo, width = 11, height = 4.5, useDingbats = FALSE)
  if (formato == "png") png(archivo, width = 2200, height = 900, res = 200)
  par(mfrow = c(1, 3), mar = c(4, 4.5, 2.5, 1))
  for (columna in c("aristas", "microorganismos", "genes")) {
    barplot(todos_resumen[[columna]], names.arg = todos_resumen$diagnostico,
            col = colores[todos_resumen$diagnostico], border = NA,
            ylab = "Cantidad", main = columna, ylim = c(0, max(todos_resumen[[columna]]) * 1.15))
    text(seq(0.7, 3.1, length.out = 3), todos_resumen[[columna]],
         labels = todos_resumen[[columna]], pos = 3, cex = 0.8)
  }
  dev.off()
}


# Plot recurrence comparisons.
for (formato in c("pdf", "png")) {
  archivo <- file.path(salida, paste0("FIG_10D_2_recurrencia_observada_nula.", formato))
  if (formato == "pdf") pdf(archivo, width = 12, height = 4.5, useDingbats = FALSE)
  if (formato == "png") png(archivo, width = 2400, height = 900, res = 200)
  par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
  for (diagnostico in diagnosticos) {
    x <- todas_aristas[todas_aristas$diagnostico == diagnostico, ]
    plot(x$recurrencia_nula_pct, x$recurrencia_pct, pch = simbolos[diagnostico],
         cex = 0.55, col = adjustcolor(colores[diagnostico], alpha.f = 0.45),
         xlim = c(0, 100), ylim = c(0, 100),
         xlab = "Recurrencia nula (%)", ylab = "Recurrencia observada (%)", main = diagnostico)
    abline(0, 1, col = "grey45", lty = 2)
    abline(h = min_recurrencia, col = "grey65", lty = 3)
  }
  dev.off()
}


# Plot mean MI comparisons.
max_mi <- max(c(todas_aristas$mi_observada_promedio, todas_aristas$mi_nula_promedio), na.rm = TRUE)
for (formato in c("pdf", "png")) {
  archivo <- file.path(salida, paste0("FIG_10D_3_MI_observada_nula.", formato))
  if (formato == "pdf") pdf(archivo, width = 12, height = 4.5, useDingbats = FALSE)
  if (formato == "png") png(archivo, width = 2400, height = 900, res = 200)
  par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
  for (diagnostico in diagnosticos) {
    x <- todas_aristas[todas_aristas$diagnostico == diagnostico, ]
    plot(x$mi_nula_promedio, x$mi_observada_promedio,
         pch = simbolos[diagnostico], cex = 0.55,
         col = adjustcolor(colores[diagnostico], alpha.f = 0.45),
         xlim = c(0, max_mi * 1.05), ylim = c(0, max_mi * 1.05),
         xlab = "MI promedio nula", ylab = "MI promedio observada", main = diagnostico)
    abline(0, 1, col = "grey45", lty = 2)
  }
  dev.off()
}


# Plot descriptive Z distributions.
max_z <- max(todas_aristas$Z_MI, na.rm = TRUE)
for (formato in c("pdf", "png")) {
  archivo <- file.path(salida, paste0("FIG_10D_4_distribucion_Z_MI.", formato))
  if (formato == "pdf") pdf(archivo, width = 12, height = 4.5, useDingbats = FALSE)
  if (formato == "png") png(archivo, width = 2400, height = 900, res = 200)
  par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
  for (diagnostico in diagnosticos) {
    x <- todas_aristas$Z_MI[todas_aristas$diagnostico == diagnostico]
    hist(x, breaks = seq(0, ceiling(max_z) + 1, by = 0.5),
         col = adjustcolor(colores[diagnostico], alpha.f = 0.8),
         border = "white", xlim = c(0, ceiling(max_z) + 1),
         main = diagnostico, xlab = "Z de MI (descriptivo)", ylab = "Asociaciones")
    abline(v = median(x, na.rm = TRUE), col = "#1F2937", lty = 2, lwd = 1.3)
  }
  dev.off()
}

for (formato in c("pdf", "png")) {
  archivo <- file.path(salida, paste0("FIG_10D_5_distribucion_grados.", formato))
  if (formato == "pdf") pdf(archivo, width = 11, height = 5, useDingbats = FALSE)
  if (formato == "png") png(archivo, width = 2200, height = 1000, res = 200)
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  for (tipo in c("microorganismo", "gen")) {
    x <- todos_nodos[todos_nodos$tipo == tipo, ]
    max_grado <- max(x$grado)
    min_pk <- min(1 / as.numeric(table(x$diagnostico)))
    plot(NA, xlim = c(1, max_grado * 1.1), ylim = c(min_pk / 2, 1.1),
         log = "xy", xlab = "Grado (k)", ylab = "P(k)",
         main = if (tipo == "microorganismo") "Microorganismos" else "Genes")
    for (diagnostico in diagnosticos) {
      y <- x$grado[x$diagnostico == diagnostico]
      f <- table(y)
      k <- as.integer(names(f))
      pk <- as.numeric(f) / length(y)
      if (length(k) > 1) {
        for (j in 2:length(k)) {
          if (k[j] == k[j - 1] + 1) {
            segments(k[j - 1], pk[j - 1], k[j], pk[j],
                     col = adjustcolor(colores[diagnostico], alpha.f = 0.62), lwd = 1.4)
          }
        }
      }
      points(k, pk, col = colores[diagnostico], pch = simbolos[diagnostico], cex = 0.8)
    }
    legend("topright", legend = diagnosticos, col = colores[diagnosticos],
           pch = simbolos[diagnosticos], bty = "n", cex = 0.8)
  }
  dev.off()
}

for (diagnostico in diagnosticos) {
  x <- todas_aristas[todas_aristas$diagnostico == diagnostico, ]
  g <- igraph::graph_from_data_frame(x[, c("from", "to"), drop = FALSE], directed = FALSE)
  comp <- igraph::components(g)
  principal <- which.max(comp$csize)
  indices_principal <- which(comp$membership == principal)
  mayor <- igraph::induced_subgraph(g, indices_principal)
  set.seed(2026)
  q <- igraph::layout_with_fr(mayor, niter = 850)
  for (eje in 1:2) {
    ancho <- diff(range(q[, eje]))
    if (ancho > 0) q[, eje] <- (q[, eje] - min(q[, eje])) / ancho
    else q[, eje] <- 0.5
  }
  posiciones <- matrix(0, nrow = igraph::vcount(g), ncol = 2)
  posiciones[indices_principal, ] <- (q - 0.5) * 2.4
  secundarios <- setdiff(order(comp$csize, decreasing = TRUE), principal)
  for (h in seq_along(secundarios)) {
    indices <- which(comp$membership == secundarios[h])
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
      r <- igraph::layout_with_fr(subred, niter = 220)
      for (eje in 1:2) {
        ancho <- diff(range(r[, eje]))
        if (ancho > 0) r[, eje] <- (r[, eje] - min(r[, eje])) / ancho
        else r[, eje] <- 0.5
      }
    } else r <- matrix(c(0.5, 0.5), nrow = 1)
    escala <- min(0.23, 0.10 + 0.025 * sqrt(length(indices)))
    posiciones[indices, 1] <- centro[1] + (r[, 1] - 0.5) * escala
    posiciones[indices, 2] <- centro[2] + (r[, 2] - 0.5) * escala
  }
  es_micro <- startsWith(igraph::V(g)$name, "micro__")
  etiquetas <- rep(NA_character_, igraph::vcount(g))
  if (etiquetar_componentes_pequenos) {
    indices_etiqueta <- which(es_micro & comp$membership != principal)
    etiquetas[indices_etiqueta] <- sub("^__", "", sub("^.*;[[:space:]]*", "", igraph::V(g)$name[indices_etiqueta]))
    etiquetas[indices_etiqueta] <- sub("^micro__", "", etiquetas[indices_etiqueta])
  }
  for (formato in c("pdf", "png")) {
    archivo <- file.path(salida, paste0("FIG_10D_6_red_consenso_", diagnostico, ".", formato))
    if (formato == "pdf") pdf(archivo, width = 12, height = 8, useDingbats = FALSE)
    if (formato == "png") png(archivo, width = 2400, height = 1600, res = 200)
    par(mar = c(1, 1, 4, 1))
    plot(g, layout = posiciones, rescale = FALSE, xlim = c(-2.95, 2.95), ylim = c(-2.95, 2.95),
         vertex.size = ifelse(es_micro, 5.2, ifelse(comp$membership == principal, 2, 1.35)),
         vertex.color = ifelse(es_micro, "#009E73", "#B3BCC8"),
         vertex.frame.color = NA, vertex.label = etiquetas, vertex.label.cex = 0.44,
         vertex.label.color = "#263445", edge.width = 0.55,
         edge.color = adjustcolor("#64748B", alpha.f = 0.36),
         main = paste("Rectum", diagnostico, "- consenso observado (70 %)") )
    legend("topleft", legend = c("Microorganismos", "Genes"),
           col = c("#009E73", "#B3BCC8"), pch = 16, bty = "n", cex = 0.8)
    dev.off()
  }
}


# Generate the final manuscript Figure 2 and diagnostic panels.

max_mi_ejes <- max(c(todas_aristas$mi_observada_promedio,
                     todas_aristas$mi_nula_promedio), na.rm = TRUE)

lim_mi <- c(0, max_mi_ejes * 1.03)


# Figure 2A: mean observed MI versus mean null MI.

for (formato in c("pdf", "png")) {

  archivo <- file.path(salida, paste0("FIG_10D_2A_mean_observed_MI_vs_mean_null_MI.", formato))

  if (formato == "pdf") {
    pdf(archivo, width = 6.8, height = 5.8, useDingbats = FALSE)
  }

  if (formato == "png") {
    png(archivo, width = 2040, height = 1740, res = 300)
  }

  par(mar = c(4.8, 5.2, 2.2, 1.2))

  plot(NA,
       xlim = lim_mi,
       ylim = lim_mi,
       xlab = "Mean null MI",
       ylab = "Mean observed MI",
       main = "")

  for (diagnostico in diagnosticos) {
    x <- todas_aristas[todas_aristas$diagnostico == diagnostico, , drop = FALSE]

    points(x$mi_nula_promedio,
           x$mi_observada_promedio,
           pch = simbolos[diagnostico],
           cex = 0.65,
           col = adjustcolor(colores[diagnostico], alpha.f = 0.35))
  }

  abline(0, 1, col = "grey45", lty = 2, lwd = 1.2)

  legend("bottomright",
         legend = diagnosticos,
         col = colores[diagnosticos],
         pch = simbolos[diagnosticos],
         pt.cex = 0.9,
         bty = "n",
         cex = 0.95)

  mtext("A", side = 3, adj = 0, line = 0.3, font = 2, cex = 1.2)

  dev.off()
}


# Figure 2B: observed recurrence versus null recurrence.

for (formato in c("pdf", "png")) {

  archivo <- file.path(salida, paste0("FIG_10D_2B_observed_recurrence_vs_null_recurrence.", formato))

  if (formato == "pdf") {
    pdf(archivo, width = 6.8, height = 5.8, useDingbats = FALSE)
  }

  if (formato == "png") {
    png(archivo, width = 2040, height = 1740, res = 300)
  }

  par(mar = c(4.8, 5.2, 2.2, 1.2))

  plot(NA,
       xlim = c(0, 100),
       ylim = c(0, 100),
       xlab = "Null recurrence (%)",
       ylab = "Observed recurrence (%)",
       main = "")

  for (diagnostico in diagnosticos) {
    x <- todas_aristas[todas_aristas$diagnostico == diagnostico, , drop = FALSE]

    points(x$recurrencia_nula_pct,
           x$recurrencia_pct,
           pch = simbolos[diagnostico],
           cex = 0.65,
           col = adjustcolor(colores[diagnostico], alpha.f = 0.35))
  }

  abline(0, 1, col = "grey45", lty = 2, lwd = 1.2)
  abline(h = min_recurrencia, col = "grey35", lty = 3, lwd = 1.2)

  legend("bottomright",
         legend = diagnosticos,
         col = colores[diagnosticos],
         pch = simbolos[diagnosticos],
         pt.cex = 0.9,
         bty = "n",
         cex = 0.95)

  mtext("B", side = 3, adj = 0, line = 0.3, font = 2, cex = 1.2)

  dev.off()
}


# Figure 2: combined A–B panel.

for (formato in c("pdf", "png")) {

  archivo <- file.path(salida, paste0("FIG_10D_2_AB_null_model_comparison.", formato))

  if (formato == "pdf") {
    pdf(archivo, width = 12.5, height = 5.8, useDingbats = FALSE)
  }

  if (formato == "png") {
    png(archivo, width = 3750, height = 1740, res = 300)
  }

  par(mfrow = c(1, 2), mar = c(4.8, 5.2, 2.2, 1.2))

  plot(NA,
       xlim = lim_mi,
       ylim = lim_mi,
       xlab = "Mean null MI",
       ylab = "Mean observed MI",
       main = "")

  for (diagnostico in diagnosticos) {
    x <- todas_aristas[todas_aristas$diagnostico == diagnostico, , drop = FALSE]

    points(x$mi_nula_promedio,
           x$mi_observada_promedio,
           pch = simbolos[diagnostico],
           cex = 0.65,
           col = adjustcolor(colores[diagnostico], alpha.f = 0.35))
  }

  abline(0, 1, col = "grey45", lty = 2, lwd = 1.2)

  legend("bottomright",
         legend = diagnosticos,
         col = colores[diagnosticos],
         pch = simbolos[diagnosticos],
         pt.cex = 0.9,
         bty = "n",
         cex = 0.95)

  mtext("A", side = 3, adj = 0, line = 0.3, font = 2, cex = 1.2)

  plot(NA,
       xlim = c(0, 100),
       ylim = c(0, 100),
       xlab = "Null recurrence (%)",
       ylab = "Observed recurrence (%)",
       main = "")

  for (diagnostico in diagnosticos) {
    x <- todas_aristas[todas_aristas$diagnostico == diagnostico, , drop = FALSE]

    points(x$recurrencia_nula_pct,
           x$recurrencia_pct,
           pch = simbolos[diagnostico],
           cex = 0.65,
           col = adjustcolor(colores[diagnostico], alpha.f = 0.35))
  }

  abline(0, 1, col = "grey45", lty = 2, lwd = 1.2)
  abline(h = min_recurrencia, col = "grey35", lty = 3, lwd = 1.2)

  legend("bottomright",
         legend = diagnosticos,
         col = colores[diagnosticos],
         pch = simbolos[diagnosticos],
         pt.cex = 0.9,
         bty = "n",
         cex = 0.95)

  mtext("B", side = 3, adj = 0, line = 0.3, font = 2, cex = 1.2)

  dev.off()
}


# Export separate diagnostic panels.

for (formato in c("pdf", "png")) {

  archivo <- file.path(salida, paste0("FIG_SUP_10D_MI_observed_vs_null_by_condition.", formato))

  if (formato == "pdf") {
    pdf(archivo, width = 12, height = 4.5, useDingbats = FALSE)
  }

  if (formato == "png") {
    png(archivo, width = 3600, height = 1350, res = 300)
  }

  par(mfrow = c(1, 3), mar = c(4.5, 4.8, 2.4, 1.2))

  for (diagnostico in diagnosticos) {
    x <- todas_aristas[todas_aristas$diagnostico == diagnostico, , drop = FALSE]

    plot(x$mi_nula_promedio,
         x$mi_observada_promedio,
         pch = simbolos[diagnostico],
         cex = 0.55,
         col = adjustcolor(colores[diagnostico], alpha.f = 0.35),
         xlim = lim_mi,
         ylim = lim_mi,
         xlab = "Mean null MI",
         ylab = "Mean observed MI",
         main = diagnostico)

    abline(0, 1, col = "grey45", lty = 2, lwd = 1.2)
  }

  dev.off()
}

for (formato in c("pdf", "png")) {

  archivo <- file.path(salida, paste0("FIG_SUP_10D_recurrence_observed_vs_null_by_condition.", formato))

  if (formato == "pdf") {
    pdf(archivo, width = 12, height = 4.5, useDingbats = FALSE)
  }

  if (formato == "png") {
    png(archivo, width = 3600, height = 1350, res = 300)
  }

  par(mfrow = c(1, 3), mar = c(4.5, 4.8, 2.4, 1.2))

  for (diagnostico in diagnosticos) {
    x <- todas_aristas[todas_aristas$diagnostico == diagnostico, , drop = FALSE]

    plot(x$recurrencia_nula_pct,
         x$recurrencia_pct,
         pch = simbolos[diagnostico],
         cex = 0.55,
         col = adjustcolor(colores[diagnostico], alpha.f = 0.35),
         xlim = c(0, 100),
         ylim = c(0, 100),
         xlab = "Null recurrence (%)",
         ylab = "Observed recurrence (%)",
         main = diagnostico)

    abline(0, 1, col = "grey45", lty = 2, lwd = 1.2)
    abline(h = min_recurrencia, col = "grey35", lty = 3, lwd = 1.2)
  }

  dev.off()
}
