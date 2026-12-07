# LORE 02 | Quality Control
# Describe library totals and zero counts without excluding paired biopsies.
# Input: 01 integration tables.
# Output: results/02_qc/02_qc_descriptivo.csv.
# Run from the R_pipeline directory. Original internal file and column names are retained.


# Create the output folder.

dir.create("results/02_qc", recursive = TRUE, showWarnings = FALSE)


# Read integration results.
datos <- read.csv("results/01_integracion/df_all_tx_micro.csv",
                  check.names = FALSE, stringsAsFactors = FALSE,
                  na.strings = c("", "NA"))
parejas <- read.csv("results/01_integracion/parejas_biopsias.csv",
                    check.names = FALSE, stringsAsFactors = FALSE,
                    na.strings = c("", "NA"))


# Identify the two omics layers.
columnas_16s <- startsWith(names(datos), "micro__")
columnas_rna <- startsWith(names(datos), "tx__")

micro <- as.matrix(datos[, columnas_16s, drop = FALSE])
rna <- as.matrix(datos[, columnas_rna, drop = FALSE])


# Match validated biopsy pairs to matrix rows.
qc <- parejas[parejas$estado == "OK", , drop = FALSE]

clave_qc <- paste(qc$micro_id, qc$rna_id, sep = "|")
clave_datos <- paste(datos$External_ID_micro, datos$External_ID_trans,
                     sep = "|")
indice <- match(clave_qc, clave_datos)

if (any(is.na(indice))) {
  stop("Hay parejas OK que no aparecen en df_all_tx_micro.csv.")
}


# Calculate library totals.
qc$total_16s <- rowSums(micro)[indice]
qc$total_rna <- rowSums(rna)[indice]


# Count individual zeros and flag empty libraries.
qc$ceros_16s <- rowSums(micro == 0)[indice]
qc$ceros_rna <- rowSums(rna == 0)[indice]

qc$porcentaje_ceros_16s <- round(100 * qc$ceros_16s / ncol(micro), 1)
qc$porcentaje_ceros_rna <- round(100 * qc$ceros_rna / ncol(rna), 1)

qc$total_cero_16s <- qc$total_16s == 0
qc$total_cero_rna <- qc$total_rna == 0


# Export descriptive QC without excluding samples.
write.csv(qc, "results/02_qc/02_qc_descriptivo.csv",
          row.names = FALSE, na = "")
