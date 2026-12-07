# LORE 12 | Go Enrichment
# Run separate GO BP and MF overrepresentation analyses with a measured, annotated gene universe. Retain BH-adjusted p < 0.05 and export lists for REVIGO.
# Input: 11 lists and gene universe; local human GO annotation.
# Output: results/12_enriquecimiento_GO: enrichment tables, input TXT files and manifest.
# Run from the R_pipeline directory. Original internal file and column names are retained.


# Set GO parameters and paths.
library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)

diagnosticos <- c("CD", "UC", "nonIBD")
ontologias <- c("BP", "MF")
minimo_genes <- 4L
p_ajustada_maxima <- 0.05
minimo_genes_termino <- 10L
maximo_genes_termino <- 500L
entrada <- "results/11_listas_GO"
salida <- "results/12_enriquecimiento_GO"
dir.create(salida, recursive = TRUE, showWarnings = FALSE)


# Intersect measured genes with recognized human symbols.
universo_tabla <- read.csv(file.path(entrada, "11_universo_genes_evaluados.csv"),
                           stringsAsFactors = FALSE)
universo <- sort(unique(universo_tabla$gen))
universo <- universo[!is.na(universo) & nzchar(universo)]
genes_conocidos <- AnnotationDbi::keys(org.Hs.eg.db, keytype = "SYMBOL")
universo_GO <- intersect(universo, genes_conocidos)
write.csv(data.frame(gen = universo_GO),
          file.path(salida, "12_universo_GO_anotado.csv"), row.names = FALSE)


# Initialize enrichment tables and the REVIGO manifest.
columnas_GO <- data.frame(
  diagnostico = character(), microorganismo = character(),
  ontologia = character(), GO_ID = character(), termino = character(),
  genes_lista = integer(), genes_lista_anotados = integer(),
  GeneRatio = character(), BgRatio = character(),
  p = numeric(), p_ajustada = numeric(), q = numeric(),
  genes_coincidentes = character(), cantidad_genes = integer(),
  stringsAsFactors = FALSE)
todos <- columnas_GO
significativos <- columnas_GO
resumen <- data.frame()
control_genes <- data.frame()
manifest_REVIGO <- data.frame()


# Run enrichment independently by diagnosis, microorganism and ontology.
for (diagnostico in diagnosticos) {
  archivo <- file.path(entrada, diagnostico, "11_genes_por_microorganismo.csv")
  lista <- read.csv(archivo, stringsAsFactors = FALSE)
  carpeta <- file.path(salida, diagnostico)
  dir.create(carpeta, recursive = TRUE, showWarnings = FALSE)
  carpeta_REVIGO <- file.path(carpeta, "REVIGO")
  dir.create(carpeta_REVIGO, recursive = TRUE, showWarnings = FALSE)
  microbios <- sort(unique(lista$microorganismo))

  for (i in seq_along(microbios)) {
    micro <- microbios[i]
    genes <- sort(unique(lista$gen[lista$microorganismo == micro]))
    genes <- genes[!is.na(genes) & nzchar(genes)]
    genes_GO <- intersect(genes, universo_GO)
    control_genes <- rbind(control_genes, data.frame(
      diagnostico = diagnostico, microorganismo = micro,
      genes_originales = length(genes), genes_anotados = length(genes_GO),
      genes_sin_anotacion = length(setdiff(genes, genes_GO)),
      stringsAsFactors = FALSE))


# Use separate BP and MF tests; apply BH correction within each analysis.
    for (ontologia in ontologias) {
      tabla <- columnas_GO
      if (length(genes_GO) >= minimo_genes) {
        enriquecimiento <- clusterProfiler::enrichGO(
          gene = genes_GO, universe = universo_GO,
          OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
          ont = ontologia, pAdjustMethod = "BH",
          pvalueCutoff = 1, qvalueCutoff = 1,
          minGSSize = minimo_genes_termino,
          maxGSSize = maximo_genes_termino,
          readable = FALSE)

        if (!is.null(enriquecimiento)) {
          resultado <- as.data.frame(enriquecimiento)
          if (nrow(resultado) > 0) {
            tabla <- data.frame(
              diagnostico = diagnostico, microorganismo = micro,
              ontologia = ontologia, GO_ID = resultado$ID,
              termino = resultado$Description,
              genes_lista = length(genes),
              genes_lista_anotados = length(genes_GO),
              GeneRatio = resultado$GeneRatio,
              BgRatio = resultado$BgRatio,
              p = resultado$pvalue,
              p_ajustada = resultado$p.adjust,
              q = resultado$qvalue,
              genes_coincidentes = resultado$geneID,
              cantidad_genes = resultado$Count,
              stringsAsFactors = FALSE)
          }
        }
      }

      buenos <- tabla[!is.na(tabla$p_ajustada) &
                      tabla$p_ajustada < p_ajustada_maxima, , drop = FALSE]
      todos <- rbind(todos, tabla)
      significativos <- rbind(significativos, buenos)
      resumen <- rbind(resumen, data.frame(
        diagnostico = diagnostico, microorganismo = micro,
        ontologia = ontologia, genes_originales = length(genes),
        genes_anotados = length(genes_GO),
        terminos_evaluados = nrow(tabla),
        terminos_significativos = nrow(buenos),
        stringsAsFactors = FALSE))

      archivo_REVIGO <- file.path(carpeta_REVIGO,
        paste0("REVIGO_micro_", sprintf("%03d", i), "_", ontologia, ".txt"))

# Write significant GO IDs and adjusted p values for REVIGO.
      if (nrow(buenos) > 0) {
        entrada_REVIGO <- buenos[!duplicated(buenos$GO_ID),
                                c("GO_ID", "p_ajustada"), drop = FALSE]
        write.table(entrada_REVIGO, archivo_REVIGO,
                    sep = "\t", quote = FALSE,
                    row.names = FALSE, col.names = FALSE)
        manifest_REVIGO <- rbind(manifest_REVIGO, data.frame(
          diagnostico = diagnostico, microorganismo = micro,
          ontologia = ontologia, archivo = archivo_REVIGO,
          terminos = nrow(entrada_REVIGO), stringsAsFactors = FALSE))
      }
    }
  }
  write.csv(todos[todos$diagnostico == diagnostico, , drop = FALSE],
            file.path(carpeta, "12_GO_todos.csv"), row.names = FALSE)
  write.csv(significativos[significativos$diagnostico == diagnostico, , drop = FALSE],
            file.path(carpeta, "12_GO_significativos.csv"), row.names = FALSE)
}


# Export combined enrichment results.
write.csv(todos, file.path(salida, "12_GO_todos.csv"), row.names = FALSE)
write.csv(significativos, file.path(salida, "12_GO_significativos.csv"), row.names = FALSE)
write.csv(resumen, file.path(salida, "12_resumen.csv"), row.names = FALSE)
write.csv(control_genes, file.path(salida, "12_control_genes.csv"), row.names = FALSE)
write.csv(manifest_REVIGO, file.path(salida, "12_manifest_REVIGO.csv"), row.names = FALSE)
