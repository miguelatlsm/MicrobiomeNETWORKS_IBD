# LORE 04 | Normalization
# Calculate 16S relative abundances and RNA CPM using original RNA library totals. Preserve individual zero values.
# Input: 01 original matrix and 03 filtered matrix.
# Output: results/04_normalizacion/04_matriz_normalizada_minima.csv.
# Run from the R_pipeline directory. Original internal file and column names are retained.


# Read filtered and original matrices.
datos <- read.csv("results/03_biomart/03_matriz_protein_coding.csv",
                  check.names = FALSE, stringsAsFactors = FALSE)
original <- read.csv("results/01_integracion/df_all_tx_micro.csv",
                     check.names = FALSE, stringsAsFactors = FALSE)


# Check paired sample identifiers and row order.
if (!identical(as.character(datos$External_ID_micro),
               as.character(original$External_ID_micro)) ||
    !identical(as.character(datos$External_ID_trans),
               as.character(original$External_ID_trans))) {
  stop("Las biopsias no coinciden entre las dos matrices.")
}


# Identify microbial and RNA columns.
columnas_16s <- startsWith(names(datos), "micro__")
columnas_rna <- startsWith(names(datos), "tx__")
columnas_rna_original <- startsWith(names(original), "tx__")


# Calculate original library totals.
total_16s <- rowSums(datos[, columnas_16s, drop = FALSE])
total_rna <- rowSums(original[, columnas_rna_original, drop = FALSE])


# Normalize microbial counts to relative abundances.
micro <- as.matrix(datos[, columnas_16s, drop = FALSE])
micro <- micro / ifelse(total_16s > 0, total_16s, NA_real_)


# Normalize retained RNA counts to CPM.
rna <- as.matrix(datos[, columnas_rna, drop = FALSE])
rna <- rna / ifelse(total_rna > 0, total_rna, NA_real_) * 1000000


# Replace counts without changing sample order.
datos[, columnas_16s] <- micro
datos[, columnas_rna] <- rna


# Keep metadata required downstream.
metadatos <- c("Participant ID", "diagnosis", "biopsy_location",
               "is_inflamed", "week_num", "visit_num",
               "External_ID_micro", "External_ID_trans")

if (!all(metadatos %in% names(datos))) stop("Faltan identificadores de muestra")
if (anyDuplicated(names(datos)[columnas_16s])) stop("Hay microorganismos duplicados")

columnas <- c(metadatos, names(datos)[columnas_16s], names(datos)[columnas_rna])
matriz_minima <- datos[, columnas, drop = FALSE]


# Export the normalized matrix.
dir.create("results/04_normalizacion", recursive = TRUE, showWarnings = FALSE)
write.csv(matriz_minima,
          "results/04_normalizacion/04_matriz_normalizada_minima.csv",
          row.names = FALSE, na = "NA")
