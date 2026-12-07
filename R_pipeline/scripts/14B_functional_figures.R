# LORE 14B | Functional Figures
# Generate final functional network and distribution figures and the supplementary microorganism degree table.
# Input: 14 functional edge and node CSV files.
# Output: results/14_red_funcional: Figures 6–8 and Table S6.
# Run from the R_pipeline directory. Original internal file and column names are retained.

library(igraph)


# Set paths and visual parameters.
entrada_fig <- "results/14_red_funcional"
salida_fig <- "results/14_red_funcional"
grupos_fig <- c("nonIBD", "CD", "UC")
letras_fig <- c(nonIBD = "A", CD = "B", UC = "C")
colores_fig <- c(nonIBD = "#008B8B", CD = "#B53A65", UC = "#28568A")
color_go_fig <- "#B3BCC8"
dpi_fig <- 300
semilla_fig <- 2026L

atraccion_compartidas <- 6
iteraciones_fig <- 2000L
grosor_hojas <- 0.85
alpha_hojas <- 0.85
grosor_compartidas <- 1.10
alpha_compartidas <- 0.95
tam_micro_fig <- 1.55
tam_go_fig <- 0.72
tam_micro_menor <- 0.78
tam_go_menor <- 0.34
altura_mayor <- 4.65
altura_menores <- 1.65
altura_leyenda <- 0.85
cex_leyenda <- 2.50
tam_micro_leyenda <- 2.45
tam_go_leyenda <- 1.95
guardar_individuales <- TRUE

dir.create(salida_fig, recursive = TRUE, showWarnings = FALSE)


# Calculate node positions with visual weights only.

dibujos_fig <- list()

for (grupo_fig in grupos_fig) {
  a_fig <- read.csv(file.path(entrada_fig,
                    paste0("14_", grupo_fig, "_aristas.csv")),
                    stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  g_fig <- graph_from_data_frame(a_fig[, c("from", "to")], directed = FALSE)
  comp_fig <- components(g_fig)
  orden_fig <- order(comp_fig$csize, decreasing = TRUE)
  componentes_fig <- list()

  for (h_fig in seq_along(orden_fig)) {
    ids_fig <- which(comp_fig$membership == orden_fig[h_fig])
    sub_fig <- induced_subgraph(g_fig, ids_fig)
    nombres_fig <- V(sub_fig)$name
    k_fig <- degree(sub_fig)
    micro_fig <- nombres_fig %in% a_fig$from
    hojas_fig <- nombres_fig[!micro_fig & k_fig == 1]
    e_fig <- as_edgelist(sub_fig, names = TRUE)
    e_hoja_fig <- e_fig[, 1] %in% hojas_fig | e_fig[, 2] %in% hojas_fig

    pesos_fig <- ifelse(e_hoja_fig, 1, atraccion_compartidas)
    set.seed(semilla_fig + h_fig)
    pos_fig <- layout_with_fr(sub_fig, weights = pesos_fig,
                              niter = iteraciones_fig, grid = "nogrid")
    rownames(pos_fig) <- nombres_fig
    colnames(pos_fig) <- c("x", "y")

    centro_fig <- (apply(pos_fig, 2, max) + apply(pos_fig, 2, min)) / 2
    pos_fig <- sweep(pos_fig, 2, centro_fig, "-")
    escala_fig <- max(abs(pos_fig))
    if (escala_fig > 0) pos_fig <- pos_fig / escala_fig
    componentes_fig[[h_fig]] <- list(pos = pos_fig, edges = e_fig,
                                      leaf_edge = e_hoja_fig,
                                      micro = nombres_fig[micro_fig],
                                      go = nombres_fig[!micro_fig])
  }
  dibujos_fig[[grupo_fig]] <- list(componentes = componentes_fig,
                                  n = vcount(g_fig),
                                  mayor = max(comp_fig$csize))
}


# Export functional network panels (Figure 6).

modos_fig <- "ABC"
if (guardar_individuales) modos_fig <- c(modos_fig, grupos_fig)

for (modo_fig in modos_fig) {
  paneles_fig <- if (modo_fig == "ABC") grupos_fig else modo_fig
  np_fig <- length(paneles_fig)
  ancho_fig <- if (np_fig == 3L) 15.6 else 5.2
  alto_fig <- 0.48 + altura_mayor + altura_menores + altura_leyenda
  for (formato_fig in c("pdf", "png")) {
    archivo_fig <- file.path(salida_fig,
                   paste0("FIG_14_funcional_COMPACT_", modo_fig, ".", formato_fig))
    if (formato_fig == "pdf") {
      pdf(archivo_fig, width = ancho_fig, height = alto_fig,
          useDingbats = FALSE, pointsize = 12)
    } else {
      png(archivo_fig, width = ancho_fig, height = alto_fig,
          units = "in", res = dpi_fig, pointsize = 12, bg = "white")
    }
    matriz_fig <- rbind(rep(1L, np_fig), 1L + seq_len(np_fig),
                        1L + np_fig + seq_len(np_fig), rep(2L + 2L*np_fig, np_fig))
    layout(matriz_fig, heights = c(0.48, altura_mayor, altura_menores, altura_leyenda))
    par(mar = c(0, 0, 0, 0), family = "sans")
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1))
    text(0.5, 0.55, if (np_fig == 3L) "Functional networks" else "Functional network",
         font = 2, cex = 1.65)

    for (grupo_fig in paneles_fig) {
      d_fig <- dibujos_fig[[grupo_fig]]
      c_fig <- d_fig$componentes[[1]]
      p_fig <- c_fig$pos
      e_fig <- c_fig$edges
      par(mar = c(0.10, 0.15, 2.65, 0.15), xaxs = "i", yaxs = "i")
      plot.new()
      margen_fig <- 0.05 * max(0.2, diff(range(p_fig[, 1])), diff(range(p_fig[, 2])))
      plot.window(xlim = range(p_fig[, 1]) + c(-1, 1)*margen_fig,
                  ylim = range(p_fig[, 2]) + c(-1, 1)*margen_fig, asp = 1)
      mtext(paste(letras_fig[grupo_fig], grupo_fig, sep = ". "),
            side = 3, line = 1.30, font = 2, cex = 1.45)
      mtext(sprintf("Largest component: %d nodes (%.1f%%)",
                    d_fig$mayor, 100*d_fig$mayor/d_fig$n),
            side = 3, line = 0.25, cex = 1.04)
      for (tipo_fig in c(TRUE, FALSE)) {
        sel_fig <- c_fig$leaf_edge == tipo_fig
        if (any(sel_fig)) {
          segments(p_fig[e_fig[sel_fig, 1], 1], p_fig[e_fig[sel_fig, 1], 2],
                   p_fig[e_fig[sel_fig, 2], 1], p_fig[e_fig[sel_fig, 2], 2],
                   col = adjustcolor(colores_fig[grupo_fig],
                           alpha.f = if (tipo_fig) alpha_hojas else alpha_compartidas),
                   lwd = if (tipo_fig) grosor_hojas else grosor_compartidas)
        }
      }
      points(p_fig[c_fig$go, , drop = FALSE], pch = 16,
             col = color_go_fig, cex = tam_go_fig)
      points(p_fig[c_fig$micro, , drop = FALSE], pch = 16,
             col = colores_fig[grupo_fig], cex = tam_micro_fig)
    }

    max_menores_fig <- 0L
    for (grupo_fig in grupos_fig) {
      max_menores_fig <- max(max_menores_fig, length(dibujos_fig[[grupo_fig]]$componentes) - 1L)
    }
    cols_max_fig <- max(1L, ceiling(max_menores_fig/3))
    filas_max_fig <- max(1L, ceiling(max_menores_fig/cols_max_fig))
    for (grupo_fig in paneles_fig) {
      d_fig <- dibujos_fig[[grupo_fig]]
      n_menores_fig <- length(d_fig$componentes) - 1L
      par(mar = c(0.05, 0.10, 1.4, 0.10), xaxs = "i", yaxs = "i")
      plot.new()
      plot.window(xlim = c(0, cols_max_fig), ylim = c(0, filas_max_fig), asp = 1)
      mtext(paste0("Other components (", n_menores_fig, ")"),
            side = 3, line = 0.2, cex = 1.05, font = 2)
      if (n_menores_fig == 0L) next
      cols_fig <- min(cols_max_fig, ceiling(n_menores_fig/2))
      for (h_fig in seq_len(n_menores_fig)) {
        c_fig <- d_fig$componentes[[h_fig + 1L]]
        p_fig <- c_fig$pos
        e_fig <- c_fig$edges
        fila_fig <- (h_fig - 1L) %/% cols_fig
        col_fig <- (h_fig - 1L) %% cols_fig
        en_fila_fig <- min(cols_fig, n_menores_fig - fila_fig*cols_fig)
        cx_fig <- (cols_max_fig - en_fila_fig)/2 + col_fig + 0.5
        cy_fig <- filas_max_fig - fila_fig - 0.5
        centro_fig <- (apply(p_fig, 2, max) + apply(p_fig, 2, min))/2
        p_fig <- sweep(p_fig, 2, centro_fig, "-")
        escala_fig <- max(abs(p_fig))
        if (escala_fig > 0) p_fig <- p_fig / escala_fig * 0.37
        p_fig <- sweep(p_fig, 2, c(cx_fig, cy_fig), "+")
        for (tipo_fig in c(TRUE, FALSE)) {
          sel_fig <- c_fig$leaf_edge == tipo_fig
          if (any(sel_fig)) {
            segments(p_fig[e_fig[sel_fig, 1], 1], p_fig[e_fig[sel_fig, 1], 2],
                     p_fig[e_fig[sel_fig, 2], 1], p_fig[e_fig[sel_fig, 2], 2],
                     col = adjustcolor(colores_fig[grupo_fig],
                             alpha.f = if (tipo_fig) alpha_hojas else alpha_compartidas),
                     lwd = if (tipo_fig) grosor_hojas else grosor_compartidas)
          }
        }
        points(p_fig[c_fig$go, , drop = FALSE], pch = 16,
               col = color_go_fig, cex = tam_go_menor)
        points(p_fig[c_fig$micro, , drop = FALSE], pch = 16,
               col = colores_fig[grupo_fig], cex = tam_micro_menor)
      }
    }
    par(mar = c(0, 0, 0, 0))
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1))
    if (np_fig == 3L) {
      ancho_micro_fig <- strwidth("Microorganisms", cex = cex_leyenda)
      ancho_go_fig <- strwidth("Host functions", cex = cex_leyenda)
      ancho_total_fig <- 0.095 + ancho_micro_fig + 0.055 + 0.027 + ancho_go_fig
      inicio_fig <- 0.5 - ancho_total_fig/2
      points(inicio_fig + c(0.012, 0.037, 0.062), rep(0.5, 3), pch = 16,
             col = colores_fig[grupos_fig], cex = tam_micro_leyenda)
      text(inicio_fig + 0.095, 0.5, "Microorganisms", adj = 0, cex = cex_leyenda)
      x_go_fig <- inicio_fig + 0.095 + ancho_micro_fig + 0.055
      points(x_go_fig, 0.5, pch = 16, col = color_go_fig, cex = tam_go_leyenda)
      text(x_go_fig + 0.027, 0.5, "Host functions", adj = 0, cex = cex_leyenda)
    } else {
      legend("center", legend = c("Microorganisms", "Host functions"),
             col = c(colores_fig[paneles_fig], color_go_fig), pch = 16,
             pt.cex = c(1.90, 1.45), cex = 1.65, horiz = TRUE, bty = "n")
    }
    dev.off()
  }
}


# Export supplementary microorganism degree table (Table S6).

metricas_fig <- read.csv(file.path(entrada_fig, "14_metricas_nodos.csv"),
                         stringsAsFactors = FALSE, fileEncoding = "UTF-8")
micro_grado_fig <- metricas_fig[metricas_fig$tipo == "micro" &
                                metricas_fig$diagnostico %in% grupos_fig, ]
ids_micro_fig <- unique(micro_grado_fig$name)
nombres_micro_fig <- sub("^.*;[[:space:]]*", "", ids_micro_fig)
nombres_micro_fig <- sub("^_+", "", nombres_micro_fig)
nombres_micro_fig <- gsub("_", " ", nombres_micro_fig, fixed = TRUE)
uncultured_fig <- tolower(nombres_micro_fig) == "uncultured"
familia_fig <- sub(";[^;]*$", "", ids_micro_fig[uncultured_fig])
familia_fig <- sub("^.*;[[:space:]]*", "", familia_fig)
familia_fig <- sub("^_+", "", familia_fig)
familia_fig <- gsub("_", " ", familia_fig, fixed = TRUE)
nombres_micro_fig[uncultured_fig] <- paste0(familia_fig, " (uncultured)")
nombres_micro_fig[nombres_micro_fig == "Escherichia Shigella"] <- "Escherichia-Shigella"
repetidos_fig <- duplicated(nombres_micro_fig) | duplicated(nombres_micro_fig, fromLast = TRUE)
nombres_micro_fig[repetidos_fig] <- ids_micro_fig[repetidos_fig]
tabla_micro_fig <- data.frame("Microbial taxon" = nombres_micro_fig,
                              check.names = FALSE, stringsAsFactors = FALSE)
for (grupo_fig in grupos_fig) {
  datos_micro_fig <- micro_grado_fig[micro_grado_fig$diagnostico == grupo_fig, ]
  grados_micro_fig <- datos_micro_fig$grado[match(ids_micro_fig, datos_micro_fig$name)]
  grados_micro_fig[is.na(grados_micro_fig)] <- 0L
  tabla_micro_fig[[paste(grupo_fig, "degree")]] <- grados_micro_fig
}
tabla_micro_fig <- tabla_micro_fig[order(tolower(tabla_micro_fig[["Microbial taxon"]])), , drop = FALSE]
write.csv(tabla_micro_fig, file.path(salida_fig, "14_grado_microorganismos_funcional.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")


# Calculate manuscript distributions from existing node metrics.

distribucion_grado_funcional <- data.frame(
  diagnostico = character(), tipo = character(), grado = integer(), Pk = numeric())
distribucion_redundancia_funcional <- data.frame(
  diagnostico = character(), tipo = character(), redundancia = numeric(),
  frecuencia = numeric(), n_validos = integer())

for (grupo_fig in grupos_fig) {
  for (tipo_fig in c("micro", "go")) {
    nodos_dist_fig <- metricas_fig[metricas_fig$diagnostico == grupo_fig &
                                   metricas_fig$tipo == tipo_fig, ]
    grados_dist_fig <- nodos_dist_fig$grado[nodos_dist_fig$grado > 0]
    if (length(grados_dist_fig) > 0L) {
      tab_fig <- table(grados_dist_fig)
      distribucion_grado_funcional <- rbind(distribucion_grado_funcional,
        data.frame(diagnostico = grupo_fig, tipo = tipo_fig,
                   grado = as.integer(names(tab_fig)),
                   Pk = as.numeric(tab_fig) / sum(tab_fig)))
    }
    valores_fig <- nodos_dist_fig$redundancia_latapy[
      nodos_dist_fig$grado >= 2 & is.finite(nodos_dist_fig$redundancia_latapy)]
    if (length(valores_fig) > 0L) {
      h_fig <- hist(valores_fig, breaks = seq(0, 1, by = 0.05),
                    plot = FALSE, include.lowest = TRUE, right = TRUE)
      distribucion_redundancia_funcional <- rbind(distribucion_redundancia_funcional,
        data.frame(diagnostico = grupo_fig, tipo = tipo_fig,
                   redundancia = h_fig$mids,
                   frecuencia = h_fig$counts / sum(h_fig$counts),
                   n_validos = length(valores_fig)))
    }
  }
}

write.csv(distribucion_grado_funcional,
          file.path(salida_fig, "14B_distribucion_grado_funcional_fig7.csv"),
          row.names = FALSE)
write.csv(distribucion_redundancia_funcional,
          file.path(salida_fig, "14B_distribucion_redundancia_funcional_fig8_bins.csv"),
          row.names = FALSE)


# Plot functional degree distributions (Figure 7).

for (formato_fig in c("pdf", "png")) {
  archivo_fig <- file.path(salida_fig,
                 paste0("FIG_7_degree_distributions_functional.", formato_fig))
  if (formato_fig == "pdf") {
    pdf(archivo_fig, width = 10, height = 5, useDingbats = FALSE, pointsize = 12)
  } else {
    png(archivo_fig, width = 10, height = 5, units = "in", res = dpi_fig,
        pointsize = 12, bg = "white")
  }
  par(mfrow = c(1, 2), mar = c(4.5, 5.4, 3, 1), family = "sans",
      cex.axis = 1.05, cex.lab = 1.15, cex.main = 1.2, las = 1)

  for (tipo_fig in c("micro", "go")) {
    datos_fig <- distribucion_grado_funcional[
      distribucion_grado_funcional$tipo == tipo_fig &
      distribucion_grado_funcional$grado > 0 & distribucion_grado_funcional$Pk > 0, ]
    titulo_fig <- if (tipo_fig == "micro") "Microorganisms" else "Host functions"
    if (nrow(datos_fig) == 0L) { plot.new(); title(main = titulo_fig); next }
    marcas_x_fig <- if (tipo_fig == "micro") c(1, 10, 100) else seq_len(max(datos_fig$grado))
    limite_x_fig <- if (tipo_fig == "micro") max(100, max(datos_fig$grado)) else max(2, max(datos_fig$grado))
    plot(NA, xlim = c(1, limite_x_fig), ylim = c(0.001, 1),
         log = "xy", axes = FALSE, xlab = "Degree (k)", ylab = "",
         main = titulo_fig)
    axis(1, at = marcas_x_fig, labels = marcas_x_fig)
    axis(2, at = c(0.001, 0.01, 0.1, 1),
         labels = expression(10^-3, 10^-2, 10^-1, 10^0), las = 1)
    mtext("P(k)", side = 2, line = 3.7, cex = 1.15, las = 0)
    box()
    for (grupo_fig in grupos_fig) {
      z_fig <- datos_fig[datos_fig$diagnostico == grupo_fig, ]
      if (nrow(z_fig) == 0L) next
      z_fig <- z_fig[order(z_fig$grado), ]
      lines(z_fig$grado, z_fig$Pk,
            col = adjustcolor(colores_fig[grupo_fig], alpha.f = 0.75), lwd = 1.3)
      points(z_fig$grado, z_fig$Pk, col = colores_fig[grupo_fig], pch = 19, cex = 0.8)
    }
    legend("topright", legend = grupos_fig, col = colores_fig[grupos_fig],
           pch = 19, lty = 1, lwd = 1.3, pt.cex = 0.9, cex = 1, bty = "n")
  }
  dev.off()
}


# Plot functional redundancy distributions (Figure 8).

for (formato_fig in c("pdf", "png")) {
  archivo_fig <- file.path(salida_fig,
                 paste0("FIG_8_redundancy_distributions_functional.", formato_fig))
  if (formato_fig == "pdf") {
    pdf(archivo_fig, width = 10, height = 5, useDingbats = FALSE, pointsize = 12)
  } else {
    png(archivo_fig, width = 10, height = 5, units = "in", res = dpi_fig,
        pointsize = 12, bg = "white")
  }
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1), family = "sans",
      cex.axis = 1.05, cex.lab = 1.15, cex.main = 1.2, las = 1)

  for (tipo_fig in c("micro", "go")) {
    datos_fig <- distribucion_redundancia_funcional[
      distribucion_redundancia_funcional$tipo == tipo_fig, ]
    titulo_fig <- if (tipo_fig == "micro") "Microorganisms" else "Host functions"
    if (nrow(datos_fig) == 0L) { plot.new(); title(main = titulo_fig); next }
    plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE,
         xlab = "Redundancy (Latapy)", ylab = "Relative frequency", main = titulo_fig)
    axis(1, at = seq(0, 1, by = 0.2))
    axis(2, at = seq(0, 1, by = 0.2))
    box()
    for (grupo_fig in grupos_fig) {
      z_fig <- datos_fig[datos_fig$diagnostico == grupo_fig, ]
      if (nrow(z_fig) == 0L) next
      z_fig <- z_fig[order(z_fig$redundancia), ]
      lines(z_fig$redundancia, z_fig$frecuencia,
            col = adjustcolor(colores_fig[grupo_fig], alpha.f = 0.75), lwd = 1.3)
      points(z_fig$redundancia, z_fig$frecuencia,
             col = colores_fig[grupo_fig], pch = 19, cex = 0.8)
    }
    legend("top", legend = grupos_fig, col = colores_fig[grupos_fig],
           pch = 19, lty = 1, lwd = 1.3, pt.cex = 0.9, cex = 1, bty = "n")
  }
  dev.off()
}
