# LORE 08B | Network Figures
# Generate final consensus figures and supplementary reference network and redundancy figures without changing the graphs.
# Input: 06 full edges, 07 consensus edges and 09 redundancy values.
# Output: results/08_recto_tablas_figuras: Figures 3–5, S2–S3.
# Run from the R_pipeline directory. Original internal file and column names are retained.

library(igraph)


# Set paths, diagnostic colors and graphical parameters.
entrada_fig <- "results/07_recto_estabilidad"
salida_fig <- "results/08_recto_tablas_figuras"
grupos_fig <- c("nonIBD", "CD", "UC")
letras_fig <- c(nonIBD = "A", CD = "B", UC = "C")
colores_fig <- c(nonIBD = "#008B8B", CD = "#B53A65", UC = "#28568A")
color_gen_fig <- "#B3BCC8"
dpi_fig <- 300
semilla_fig <- 2026L

radio_hojas <- 1.25
variacion_angular <- 0.42
radio_min_relativo <- 0.50
radio_max_relativo <- 1.00
grosor_hojas <- 0.60
alpha_hojas <- 0.55
grosor_compartidas <- 0.95
alpha_compartidas <- 0.85
tam_micro_fig <- 1.35
tam_gen_fig <- 0.50
tam_micro_menor <- 0.65
tam_gen_menor <- 0.28
altura_mayor <- 4.65
altura_menores <- 1.65
altura_leyenda <- 0.75
cex_leyenda <- 2.10
tam_micro_leyenda <- 2.10
tam_gen_leyenda <- 1.60
guardar_individuales <- TRUE


# Choose which figure blocks to generate.
generar_principales <- TRUE
generar_suplementarias <- TRUE

entrada_completa_supl <- "results/06_recto_MI"
archivo_redundancia_supl <- "results/09_recto_redundancia/9_redundancia_por_nodo.csv"
iteraciones_completa_supl <- 300L
alpha_completa_supl <- 0.18
grosor_completa_supl <- 0.40
tam_micro_completa_supl <- 0.90
tam_gen_completa_supl <- 0.28

dir.create(salida_fig, recursive = TRUE, showWarnings = FALSE)

if (generar_principales) {


# Calculate reproducible node positions by component.

dibujos_fig <- list()

for (grupo_fig in grupos_fig) {
  a_fig <- read.csv(file.path(entrada_fig,
                    paste0("7_aristas_consenso_", grupo_fig, ".csv")),
                    stringsAsFactors = FALSE)
  g_fig <- graph_from_data_frame(a_fig[, c("from", "to")], directed = FALSE)
  comp_fig <- components(g_fig)
  orden_fig <- order(comp_fig$csize, decreasing = TRUE)
  componentes_fig <- list()

  for (h_fig in seq_along(orden_fig)) {
    ids_fig <- which(comp_fig$membership == orden_fig[h_fig])
    sub_fig <- induced_subgraph(g_fig, ids_fig)
    nombres_fig <- V(sub_fig)$name
    k_fig <- degree(sub_fig)
    micro_fig <- startsWith(nombres_fig, "micro__")
    hoja_fig <- !micro_fig & k_fig == 1
    nucleo_fig <- induced_subgraph(sub_fig, which(!hoja_fig))
    pos_fig <- matrix(0, nrow = vcount(sub_fig), ncol = 2,
                      dimnames = list(nombres_fig, c("x", "y")))
    set.seed(semilla_fig + h_fig)
    if (vcount(nucleo_fig) > 1L) {
      q_fig <- layout_with_fr(nucleo_fig, niter = 1000L)
      centro_fig <- (apply(q_fig, 2, max) + apply(q_fig, 2, min)) / 2
      q_fig <- sweep(q_fig, 2, centro_fig, "-")
      escala_fig <- max(abs(q_fig))
      if (escala_fig > 0) q_fig <- q_fig / escala_fig
      pos_fig[V(nucleo_fig)$name, ] <- q_fig
    }
    micros_fig <- nombres_fig[micro_fig]
    hojas_fig <- nombres_fig[hoja_fig]

    for (hub_fig in micros_fig) {
      vecinos_fig <- as_ids(neighbors(sub_fig, hub_fig))
      satelites_fig <- sort(intersect(vecinos_fig, hojas_fig))
      n_hojas_fig <- length(satelites_fig)
      if (n_hojas_fig == 0L) next

      centro_hub_fig <- pos_fig[hub_fig, ]
      otros_fig <- setdiff(micros_fig, hub_fig)
      radio_fig <- radio_hojas * (0.13 + 0.018 * sqrt(n_hojas_fig))
      if (length(otros_fig) > 0L) {
        dist_fig <- sqrt(rowSums(sweep(pos_fig[otros_fig, , drop = FALSE],
                                      2, centro_hub_fig, "-")^2))
        radio_fig <- min(radio_fig, 0.45 * min(dist_fig))
      }
      radio_fig <- max(0.065, radio_fig)
      paso_fig <- 2 * pi / n_hojas_fig
      fase_fig <- runif(1, 0, 2*pi)
      angulos_fig <- fase_fig + paso_fig * (seq_len(n_hojas_fig) - 1) +
                     runif(n_hojas_fig, -variacion_angular, variacion_angular) * paso_fig
      r_fig <- radio_fig * runif(n_hojas_fig, radio_min_relativo, radio_max_relativo)
      pos_fig[satelites_fig, 1] <- centro_hub_fig[1] + r_fig * cos(angulos_fig)
      pos_fig[satelites_fig, 2] <- centro_hub_fig[2] + r_fig * sin(angulos_fig)
    }
    e_fig <- as_edgelist(sub_fig, names = TRUE)
    e_hoja_fig <- e_fig[, 1] %in% hojas_fig | e_fig[, 2] %in% hojas_fig
    componentes_fig[[h_fig]] <- list(pos = pos_fig, edges = e_fig,
                                      leaf_edge = e_hoja_fig,
                                      micro = nombres_fig[micro_fig],
                                      genes = nombres_fig[!micro_fig])
  }
  dibujos_fig[[grupo_fig]] <- list(componentes = componentes_fig,
                                  n = vcount(g_fig),
                                  mayor = max(comp_fig$csize))
}


# Export consensus network panels (Figure 3).

modos_fig <- "ABC"
if (guardar_individuales) modos_fig <- c(modos_fig, grupos_fig)

for (modo_fig in modos_fig) {
  paneles_fig <- if (modo_fig == "ABC") grupos_fig else modo_fig
  np_fig <- length(paneles_fig)
  ancho_fig <- if (np_fig == 3L) 15.6 else 5.2
  alto_fig <- 0.48 + altura_mayor + altura_menores + altura_leyenda
  for (formato_fig in c("pdf", "png")) {
    archivo_fig <- file.path(salida_fig,
                   paste0("FIG_8_consenso_ORGANIC_", modo_fig, ".", formato_fig))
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
    text(0.5, 0.55, if (np_fig == 3L) "Consensus networks" else "Consensus network",
         font = 2, cex = 1.65)

    for (grupo_fig in paneles_fig) {
      d_fig <- dibujos_fig[[grupo_fig]]
      c_fig <- d_fig$componentes[[1]]
      p_fig <- c_fig$pos
      e_fig <- c_fig$edges
      par(mar = c(0.10, 0.15, 2.65, 0.15), xaxs = "i", yaxs = "i")
      plot.new()
      margen_fig <- 0.06 * max(0.2, diff(range(p_fig[, 1])), diff(range(p_fig[, 2])))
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
      points(p_fig[c_fig$genes, , drop = FALSE], pch = 16,
             col = color_gen_fig, cex = tam_gen_fig)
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
        points(p_fig[c_fig$genes, , drop = FALSE], pch = 16,
               col = color_gen_fig, cex = tam_gen_menor)
        points(p_fig[c_fig$micro, , drop = FALSE], pch = 16,
               col = colores_fig[grupo_fig], cex = tam_micro_menor)
      }
    }
    par(mar = c(0, 0, 0, 0))
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1))
    if (np_fig == 3L) {
      ancho_micro_fig <- strwidth("Microorganisms", cex = cex_leyenda)
      ancho_gen_fig <- strwidth("Host genes", cex = cex_leyenda)
      ancho_total_fig <- 0.095 + ancho_micro_fig + 0.055 + 0.027 + ancho_gen_fig
      inicio_fig <- 0.5 - ancho_total_fig/2
      points(inicio_fig + c(0.012, 0.037, 0.062), rep(0.5, 3), pch = 16,
             col = colores_fig[grupos_fig], cex = tam_micro_leyenda)
      text(inicio_fig + 0.095, 0.5, "Microorganisms", adj = 0, cex = cex_leyenda)
      x_gen_fig <- inicio_fig + 0.095 + ancho_micro_fig + 0.055
      points(x_gen_fig, 0.5, pch = 16, col = color_gen_fig, cex = tam_gen_leyenda)
      text(x_gen_fig + 0.027, 0.5, "Host genes", adj = 0, cex = cex_leyenda)
    } else {
      legend("center", legend = c("Microorganisms", "Host genes"),
             col = c(colores_fig[paneles_fig], color_gen_fig), pch = 16,
             pt.cex = c(1.60, 1.20), cex = 1.50, horiz = TRUE, bty = "n")
    }
    dev.off()
  }
}


# Calculate degree and redundancy distributions from consensus edges.

distribucion_grado_consenso <- data.frame(
  diagnostico = character(),
  tipo = character(),
  grado = integer(),
  Pk = numeric(),
  stringsAsFactors = FALSE
)

distribucion_redundancia_consenso <- data.frame(
  diagnostico = character(),
  tipo = character(),
  redundancia = numeric(),
  frecuencia = numeric(),
  n_validos = integer(),
  stringsAsFactors = FALSE
)

for (grupo_fig in grupos_fig) {
  a_fig <- read.csv(file.path(entrada_fig,
                    paste0("7_aristas_consenso_", grupo_fig, ".csv")),
                    stringsAsFactors = FALSE)
  g_fig <- graph_from_data_frame(a_fig[, c("from", "to")], directed = FALSE)
  nombres_fig <- V(g_fig)$name
  micro_fig <- startsWith(nombres_fig, "micro__")
  k_fig <- degree(g_fig)

  for (tipo_fig in c("micro", "gene")) {
    idx_fig <- if (tipo_fig == "micro") micro_fig else !micro_fig
    grados_fig <- as.integer(k_fig[idx_fig])
    if (length(grados_fig) == 0L) next
    tab_fig <- table(grados_fig)
    distribucion_grado_consenso <- rbind(
      distribucion_grado_consenso,
      data.frame(
        diagnostico = grupo_fig,
        tipo = tipo_fig,
        grado = as.integer(names(tab_fig)),
        Pk = as.numeric(tab_fig) / sum(tab_fig),
        stringsAsFactors = FALSE
      )
    )
  }

  vecinos_fig <- as_adj_list(g_fig, mode = "all")
  redundancia_fig <- rep(NA_real_, vcount(g_fig))
  for (i_fig in seq_len(vcount(g_fig))) {
    if (k_fig[i_fig] < 2L) next
    pares_fig <- combn(as.integer(vecinos_fig[[i_fig]]), 2)
    alternativos_fig <- 0L
    for (j_fig in seq_len(ncol(pares_fig))) {
      comunes_fig <- intersect(
        as.integer(vecinos_fig[[pares_fig[1, j_fig]]]),
        as.integer(vecinos_fig[[pares_fig[2, j_fig]]])
      )
      if (length(comunes_fig) > 1L) alternativos_fig <- alternativos_fig + 1L
    }
    redundancia_fig[i_fig] <- alternativos_fig / ncol(pares_fig)
  }

  for (tipo_fig in c("micro", "gene")) {
    idx_fig <- if (tipo_fig == "micro") micro_fig else !micro_fig
    valores_fig <- redundancia_fig[idx_fig]
    valores_fig <- valores_fig[!is.na(valores_fig)]
    if (length(valores_fig) == 0L) next
    h_fig <- hist(valores_fig, breaks = seq(0, 1, by = 0.05),
                  plot = FALSE, include.lowest = TRUE, right = TRUE)
    distribucion_redundancia_consenso <- rbind(
      distribucion_redundancia_consenso,
      data.frame(
        diagnostico = grupo_fig,
        tipo = tipo_fig,
        redundancia = h_fig$mids,
        frecuencia = h_fig$counts / sum(h_fig$counts),
        n_validos = length(valores_fig),
        stringsAsFactors = FALSE
      )
    )
  }
}

write.csv(distribucion_grado_consenso,
          file.path(salida_fig, "8B_distribucion_grado_consenso_fig4.csv"),
          row.names = FALSE)
write.csv(distribucion_redundancia_consenso,
          file.path(salida_fig, "8B_distribucion_redundancia_consenso_fig5_bins.csv"),
          row.names = FALSE)


# Plot consensus degree distributions (Figure 4).

for (formato_fig in c("pdf", "png")) {
  archivo_fig <- file.path(salida_fig,
                 paste0("FIG_4_degree_distributions_consensus.", formato_fig))
  if (formato_fig == "pdf") {
    pdf(archivo_fig, width = 10, height = 5, useDingbats = FALSE, pointsize = 12)
  } else {
    png(archivo_fig, width = 10, height = 5, units = "in", res = dpi_fig,
        pointsize = 12, bg = "white")
  }
  par(mfrow = c(1, 2), mar = c(4.5, 5.4, 3, 1), family = "sans",
      cex.axis = 1.05, cex.lab = 1.15, cex.main = 1.2, las = 1)

  for (tipo_fig in c("micro", "gene")) {
    datos_fig <- distribucion_grado_consenso[
      distribucion_grado_consenso$tipo == tipo_fig &
      distribucion_grado_consenso$grado > 0 & distribucion_grado_consenso$Pk > 0, ]
    titulo_fig <- if (tipo_fig == "micro") "Microorganisms" else "Host genes"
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


# Plot consensus redundancy distributions (Figure 5).

for (formato_fig in c("pdf", "png")) {
  archivo_fig <- file.path(salida_fig,
                 paste0("FIG_5_redundancy_distributions_consensus.", formato_fig))
  if (formato_fig == "pdf") {
    pdf(archivo_fig, width = 10, height = 5, useDingbats = FALSE, pointsize = 12)
  } else {
    png(archivo_fig, width = 10, height = 5, units = "in", res = dpi_fig,
        pointsize = 12, bg = "white")
  }
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1), family = "sans",
      cex.axis = 1.05, cex.lab = 1.15, cex.main = 1.2, las = 1)

  for (tipo_fig in c("micro", "gene")) {
    datos_fig <- distribucion_redundancia_consenso[
      distribucion_redundancia_consenso$tipo == tipo_fig, ]
    titulo_fig <- if (tipo_fig == "micro") "Microorganisms" else "Host genes"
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
}


# Read full reference edges and precomputed redundancy.

if (generar_suplementarias) {

redundancia_supl <- read.csv(archivo_redundancia_supl, stringsAsFactors = FALSE)
redundancia_supl <- redundancia_supl[redundancia_supl$red == "completa", ]

redes_supl <- list()
resumen_supl <- data.frame()
distribucion_supl <- data.frame()

for (grupo_fig in grupos_fig) {
  aristas_supl <- read.csv(file.path(entrada_completa_supl, grupo_fig,
                          "completa", "por_corrida", "aristas_0000.csv"),
                          stringsAsFactors = FALSE)
  g_supl <- graph_from_data_frame(aristas_supl[, c("from", "to")], directed = FALSE)
  nombres_supl <- V(g_supl)$name
  micro_supl <- startsWith(nombres_supl, "micro__")
  grados_supl <- degree(g_supl)
  comp_supl <- components(g_supl)
  resumen_supl <- rbind(resumen_supl, data.frame(
    condition = grupo_fig, nodes = vcount(g_supl), edges = ecount(g_supl),
    microorganisms = sum(micro_supl), host_genes = sum(!micro_supl),
    connected_components = comp_supl$no, largest_component = max(comp_supl$csize),
    largest_component_percent = 100 * max(comp_supl$csize) / vcount(g_supl)))

  z_supl <- redundancia_supl[redundancia_supl$diagnostico == grupo_fig, ]
  orden_supl <- match(nombres_supl, z_supl$nodo)
  stopifnot(nrow(z_supl) == vcount(g_supl), !anyDuplicated(z_supl$nodo),
            !anyNA(orden_supl),
            all(z_supl$grado[orden_supl] == grados_supl))
  r_supl <- z_supl$redundancia_latapy[orden_supl]
  stopifnot(all(is.finite(r_supl[grados_supl >= 2])),
            all(r_supl[grados_supl >= 2] >= 0 & r_supl[grados_supl >= 2] <= 1))
  r_supl[grados_supl < 2] <- NA_real_

  for (tipo_fig in c("micro", "gene")) {
    idx_supl <- if (tipo_fig == "micro") micro_supl else !micro_supl
    valores_supl <- r_supl[idx_supl & grados_supl >= 2]
    if (!length(valores_supl)) next
    h_supl <- hist(valores_supl, breaks = seq(0, 1, by = 0.05),
                   plot = FALSE, include.lowest = TRUE, right = TRUE)
    distribucion_supl <- rbind(distribucion_supl, data.frame(
      diagnostico = grupo_fig, tipo = tipo_fig, redundancia = h_supl$mids,
      frecuencia = h_supl$counts / sum(h_supl$counts),
      n_validos = length(valores_supl)))
  }

  set.seed(semilla_fig)
  pos_supl <- layout_with_fr(g_supl, niter = iteraciones_completa_supl,
                             grid = "grid")
  rownames(pos_supl) <- nombres_supl
  redes_supl[[grupo_fig]] <- list(pos = pos_supl,
    edges = as_edgelist(g_supl, names = TRUE), micro = micro_supl,
    n = vcount(g_supl), m = ecount(g_supl), componentes = comp_supl$no)
}

write.csv(resumen_supl, file.path(salida_fig, "8B_FIG_S2_network_summary.csv"), row.names = FALSE)
write.csv(distribucion_supl, file.path(salida_fig, "8B_FIG_S3_redundancy_bins.csv"), row.names = FALSE)


# Export reference network panels (Figure S2).

modos_supl <- "ABC"
if (guardar_individuales) modos_supl <- c(modos_supl, grupos_fig)

for (modo_fig in modos_supl) {
  paneles_fig <- if (modo_fig == "ABC") grupos_fig else modo_fig
  np_fig <- length(paneles_fig)
  ancho_fig <- if (np_fig == 3L) 15.6 else 5.2
  alto_fig <- 6.4
  nombre_supl <- if (np_fig == 3L) "FIG_S2_complete_bipartite_networks" else
    paste0("FIG_S2_complete_bipartite_networks_", modo_fig)
  for (formato_fig in c("pdf", "png")) {
    archivo_fig <- file.path(salida_fig, paste0(nombre_supl, ".", formato_fig))
    if (formato_fig == "pdf") {
      pdf(archivo_fig, width = ancho_fig, height = alto_fig,
          useDingbats = FALSE, pointsize = 12)
    } else {
      png(archivo_fig, width = ancho_fig, height = alto_fig, units = "in",
          res = dpi_fig, pointsize = 12, bg = "white")
    }
    layout(rbind(rep(1L, np_fig), 1L + seq_len(np_fig), rep(2L + np_fig, np_fig)),
           heights = c(0.48, 5.15, 0.77))
    par(mar = c(0, 0, 0, 0), family = "sans")
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1))
    text(0.5, 0.55, if (np_fig == 3L) "Full reference networks" else "Full reference network",
         font = 2, cex = 1.65)

    for (grupo_fig in paneles_fig) {
      d_supl <- redes_supl[[grupo_fig]]
      p_supl <- d_supl$pos
      e_supl <- d_supl$edges
      par(mar = c(0.10, 0.15, 2.65, 0.15), xaxs = "i", yaxs = "i")
      plot.new()
      margen_supl <- 0.06 * max(0.2, diff(range(p_supl[, 1])), diff(range(p_supl[, 2])))
      plot.window(xlim = range(p_supl[, 1]) + c(-1, 1)*margen_supl,
                  ylim = range(p_supl[, 2]) + c(-1, 1)*margen_supl, asp = 1)
      mtext(paste(letras_fig[grupo_fig], grupo_fig, sep = ". "),
            side = 3, line = 1.30, font = 2, cex = 1.45)
      mtext(sprintf("%s nodes; %s edges", format(d_supl$n, big.mark = ",", trim = TRUE),
                    format(d_supl$m, big.mark = ",", trim = TRUE)),
            side = 3, line = 0.25, cex = 1.04)
      segments(p_supl[e_supl[, 1], 1], p_supl[e_supl[, 1], 2],
               p_supl[e_supl[, 2], 1], p_supl[e_supl[, 2], 2],
               col = adjustcolor(colores_fig[grupo_fig], alpha.f = alpha_completa_supl),
               lwd = grosor_completa_supl)
      points(p_supl[!d_supl$micro, , drop = FALSE], pch = 16,
             col = adjustcolor(color_gen_fig, alpha.f = 0.8), cex = tam_gen_completa_supl)
      points(p_supl[d_supl$micro, , drop = FALSE], pch = 16,
             col = colores_fig[grupo_fig], cex = tam_micro_completa_supl)
    }

    par(mar = c(0, 0, 0, 0))
    plot.new()
    plot.window(xlim = c(0, 1), ylim = c(0, 1))
    if (np_fig == 3L) {
      ancho_micro_fig <- strwidth("Microorganisms", cex = cex_leyenda)
      ancho_gen_fig <- strwidth("Host genes", cex = cex_leyenda)
      ancho_total_fig <- 0.095 + ancho_micro_fig + 0.055 + 0.027 + ancho_gen_fig
      inicio_fig <- 0.5 - ancho_total_fig/2
      points(inicio_fig + c(0.012, 0.037, 0.062), rep(0.5, 3), pch = 16,
             col = colores_fig[grupos_fig], cex = tam_micro_leyenda)
      text(inicio_fig + 0.095, 0.5, "Microorganisms", adj = 0, cex = cex_leyenda)
      x_gen_fig <- inicio_fig + 0.095 + ancho_micro_fig + 0.055
      points(x_gen_fig, 0.5, pch = 16, col = color_gen_fig, cex = tam_gen_leyenda)
      text(x_gen_fig + 0.027, 0.5, "Host genes", adj = 0, cex = cex_leyenda)
    } else {
      legend("center", legend = c("Microorganisms", "Host genes"),
             col = c(colores_fig[paneles_fig], color_gen_fig), pch = 16,
             pt.cex = c(1.60, 1.20), cex = 1.50, horiz = TRUE, bty = "n")
    }
    dev.off()
  }
}


# Plot reference redundancy distributions (Figure S3).
for (formato_fig in c("pdf", "png")) {
  archivo_fig <- file.path(salida_fig,
                 paste0("FIG_S3_redundancy_complete_networks.", formato_fig))
  if (formato_fig == "pdf") {
    pdf(archivo_fig, width = 10, height = 5, useDingbats = FALSE, pointsize = 12)
  } else {
    png(archivo_fig, width = 10, height = 5, units = "in", res = dpi_fig,
        pointsize = 12, bg = "white")
  }
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1), family = "sans",
      cex.axis = 1.05, cex.lab = 1.15, cex.main = 1.2, las = 1)

  for (tipo_fig in c("micro", "gene")) {
    datos_fig <- distribucion_supl[
      distribucion_supl$tipo == tipo_fig, ]
    titulo_fig <- if (tipo_fig == "micro") "Microorganisms" else "Host genes"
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

}


# Combine the three individual reference PNG files into the submitted Figure S2.

library(magick)

salida_fig <- "results/08_recto_tablas_figuras"

img_nonIBD <- image_read(file.path(salida_fig,
                                   "FIG_S2_complete_bipartite_networks_nonIBD.png"))

img_CD <- image_read(file.path(salida_fig,
                               "FIG_S2_complete_bipartite_networks_CD.png"))

img_UC <- image_read(file.path(salida_fig,
                               "FIG_S2_complete_bipartite_networks_UC.png"))

panel_S2 <- image_append(c(img_nonIBD, img_CD, img_UC),
                         stack = FALSE)

image_write(panel_S2,
            path = file.path(salida_fig, "Figure_S2.png"),
            format = "png",
            density = "300x300")
