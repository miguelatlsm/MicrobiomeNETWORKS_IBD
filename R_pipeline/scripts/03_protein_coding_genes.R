# LORE 03 | Protein Coding Genes
# Use the September 2025 Ensembl archive to retain unambiguously protein-coding HGNC symbols.
# Input: 01 integrated matrix; online BioMart.
# Output: results/03_biomart: annotation, summary and filtered matrix.
# Run from the R_pipeline directory. Original internal file and column names are retained.

library(biomaRt)


# Read RNA identifiers from the integrated matrix.
entrada <- "results/01_integracion/df_all_tx_micro.csv"
salida <- "results/03_biomart"
dir.create(salida, recursive = TRUE, showWarnings = FALSE)
datos <- read.csv(entrada, check.names = FALSE, stringsAsFactors = FALSE)
columnas <- names(datos)[startsWith(names(datos), "tx__")]
ids <- sub("^tx__", "", columnas)
if (length(ids) == 0 || anyDuplicated(ids) || any(ids == "")) stop("Revisar nombres tx__")


# Retrieve gene annotations from the fixed Ensembl archive.
options(timeout = 240)
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl",
                      host = "https://sep2025.archive.ensembl.org")
mart <- unique(getBM(attributes = c("ensembl_gene_id", "hgnc_symbol", "gene_biotype"),
                     mart = ensembl))
mart <- mart[!is.na(mart$hgnc_symbol) & mart$hgnc_symbol != "" &
             !is.na(mart$gene_biotype) & mart$gene_biotype != "", , drop = FALSE]
if (nrow(mart) == 0) stop("BioMart no devolvio anotaciones")


# Identify exclusively protein-coding symbols.
codificantes <- unique(mart$hgnc_symbol[mart$gene_biotype == "protein_coding"])
no_codificantes <- unique(mart$hgnc_symbol[mart$gene_biotype != "protein_coding"])
ambiguos <- intersect(codificantes, no_codificantes)
codificantes <- setdiff(codificantes, ambiguos)
indices <- match(ids, mart$hgnc_symbol)
anotacion <- data.frame(
  columna_original = columnas, id_original = ids,
  ensembl_gene_id = mart$ensembl_gene_id[indices],
  hgnc_symbol = mart$hgnc_symbol[indices],
  gene_biotype = mart$gene_biotype[indices],
  estado = "SIN_ANOTACION", stringsAsFactors = FALSE)
anotacion$estado[!is.na(indices)] <- "NO_CODIFICANTE"
anotacion$estado[ids %in% codificantes] <- "PROTEIN_CODING"
anotacion$estado[ids %in% ambiguos] <- "AMBIGUO"


# Export filtered data and the annotation audit.
conservar <- anotacion$columna_original[anotacion$estado == "PROTEIN_CODING"]
if (length(conservar) == 0) stop("No se reconocieron genes codificantes")
matriz <- datos[, !startsWith(names(datos), "tx__") | names(datos) %in% conservar,
                drop = FALSE]
resumen <- data.frame(
  categoria = c("Muestras", "Categorias_16S", "RNA_originales", "Protein_coding",
                "No_codificantes", "Ambiguos", "Sin_anotacion"),
  cantidad = c(nrow(datos), sum(startsWith(names(datos), "micro__")), length(ids),
               sum(anotacion$estado == "PROTEIN_CODING"),
               sum(anotacion$estado == "NO_CODIFICANTE"),
               sum(anotacion$estado == "AMBIGUO"),
               sum(anotacion$estado == "SIN_ANOTACION")))
write.csv(anotacion, file.path(salida, "03_anotacion_genes.csv"), row.names = FALSE)
write.csv(resumen, file.path(salida, "03_resumen_biomart.csv"), row.names = FALSE)
write.csv(matriz, file.path(salida, "03_matriz_protein_coding.csv"), row.names = FALSE)
