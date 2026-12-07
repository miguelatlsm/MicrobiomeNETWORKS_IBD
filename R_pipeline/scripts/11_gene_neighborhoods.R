# LORE 11 | Gene Neighborhoods
# Extract host gene neighborhoods of observed consensus microorganisms and the measured gene universe. Require at least four neighboring genes for GO input.
# Input: 04 normalized matrix and 07 consensus.
# Output: results/11_listas_GO: gene lists, universe and summaries.
# Run from the R_pipeline directory. Original internal file and column names are retained.


# Set paths and the minimum neighborhood size.

minimo_genes <- 4L
diagnosticos <- c("CD", "UC", "nonIBD")
entrada_consensos <- "results/07_recto_estabilidad"
entrada_normalizada <- "results/04_normalizacion/04_matriz_normalizada_minima.csv"
salida <- "results/11_listas_GO"
dir.create(salida, recursive = TRUE, showWarnings = FALSE)


# Extract the measured gene universe.
datos <- read.csv(entrada_normalizada, check.names = FALSE, stringsAsFactors = FALSE)
nombres_genes <- names(datos)[startsWith(names(datos), "tx__")]
universo <- sort(unique(sub("^tx__", "", nombres_genes)))
write.csv(data.frame(gen = universo), file.path(salida, "11_universo_genes_evaluados.csv"),
          row.names = FALSE)


# Collect gene neighborhoods independently by diagnosis.
resumen <- data.frame()
conteos <- data.frame()
for (diagnostico in diagnosticos) {
  archivo <- file.path(entrada_consensos, paste0("7_aristas_consenso_", diagnostico, ".csv"))
  aristas <- read.csv(archivo, stringsAsFactors = FALSE, check.names = FALSE)
  aristas <- aristas[aristas$recurrencia_pct >= 70, , drop = FALSE]
  aristas$microorganismo <- aristas$from
  aristas$gen <- sub("^tx__", "", aristas$to)
  aristas$genero_etiqueta <- sub("^.*; __", "", aristas$microorganismo)
  aristas <- aristas[!duplicated(aristas[, c("microorganismo", "gen")]), , drop = FALSE]
  carpeta <- file.path(salida, diagnostico)
  dir.create(carpeta, recursive = TRUE, showWarnings = FALSE)
  write.csv(aristas, file.path(carpeta, "11_todas_aristas_consenso.csv"), row.names = FALSE)

  microbios <- sort(unique(aristas$microorganismo))
  lista <- data.frame(diagnostico = character(), microorganismo = character(),
                      gen = character(), stringsAsFactors = FALSE)
  for (micro in microbios) {
    genes <- sort(unique(aristas$gen[aristas$microorganismo == micro]))
    valido <- length(genes) >= minimo_genes
    conteos <- rbind(conteos, data.frame(diagnostico = diagnostico,
                      microorganismo = micro, genes_vecinos = length(genes),
                      apto_GO = valido, stringsAsFactors = FALSE))
    if (valido) {
      lista <- rbind(lista, data.frame(diagnostico = diagnostico,
                          microorganismo = micro, gen = genes,
                          stringsAsFactors = FALSE))
    }
  }

# Export eligible lists and neighborhood counts.
  write.csv(lista, file.path(carpeta, "11_genes_por_microorganismo.csv"), row.names = FALSE)
  write.csv(conteos[conteos$diagnostico == diagnostico, , drop = FALSE],
            file.path(carpeta, "11_conteo_genes_por_microorganismo.csv"), row.names = FALSE)
  resumen <- rbind(resumen, data.frame(
    diagnostico = diagnostico, aristas_consenso = nrow(aristas),
    microorganismos_consenso = length(unique(aristas$microorganismo)),
    genes_distintos_consenso = length(unique(aristas$gen)),
    microorganismos_con_minimo = length(unique(lista$microorganismo)),
    aristas_para_GO = nrow(lista), genes_distintos_para_GO = length(unique(lista$gen)),
    stringsAsFactors = FALSE))
}


# Export combined summaries.
write.csv(resumen, file.path(salida, "11_resumen.csv"), row.names = FALSE)
write.csv(conteos, file.path(salida, "11_conteo_genes_todos.csv"), row.names = FALSE)
