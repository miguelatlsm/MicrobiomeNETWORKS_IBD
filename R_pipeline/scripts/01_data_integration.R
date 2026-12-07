# LORE 01 | Data Integration
# Match biopsy-derived 16S and RNA profiles using metadata, biopsy identifiers and sample IDs. Aggregate identical microbial taxonomies; retain all valid pairs.
# Input: data/raw: metadata CSV and two uncompressed TSV files.
# Output: results/01_integracion: metadata, pairing audit and integrated matrix.
# Run from the R_pipeline directory. Original internal file and column names are retained.


# Read raw metadata and omics tables.

dir.create("results/01_integracion", recursive = TRUE, showWarnings = FALSE)

meta <- read.csv("data/raw/hmp2_metadata_2018-08-20.csv",
                 check.names = FALSE, stringsAsFactors = FALSE,
                 na.strings = c("", "NA"))
micro <- read.delim("data/raw/taxonomic_profiles.tsv",
                    check.names = FALSE, stringsAsFactors = FALSE)
tx <- read.delim("data/raw/host_tx_counts.tsv",
                 check.names = FALSE, stringsAsFactors = FALSE)


# Select relevant metadata records.

flora <- c("Rectum Flora:", "Ileum flora:",
           "Other inflamed flora:", "Non-inflamed flora:")
dna <- c("Rectum DNA/RNA:", "Ileum DNA/RNA:",
         "Other Inflamed DNA/RNA:", "Non-inflamed DNA/RNA:")
tipo <- c("recto", "ileon", "otro_inflamado", "no_inflamado")

obligatorias <- c("Participant ID", "External ID", "data_type",
                  "week_num", "visit_num", "diagnosis",
                  "biopsy_location", "is_inflamed", flora, dna)
faltantes <- setdiff(obligatorias, names(meta))
if (length(faltantes) > 0) {
  stop("Faltan columnas en metadatos: ", paste(faltantes, collapse = ", "))
}

meta_clean <- meta[meta$data_type %in%
                     c("biopsy_16S", "host_transcriptomics"), , drop = FALSE]
meta_micro <- meta_clean[meta_clean$data_type == "biopsy_16S", , drop = FALSE]
meta_tx <- meta_clean[meta_clean$data_type == "host_transcriptomics", , drop = FALSE]


# Initialize candidate 16S biopsy pairs.

parejas <- data.frame(
  paciente = as.character(meta_micro[["Participant ID"]]),
  diagnostico = as.character(meta_micro$diagnosis),
  semana = meta_micro$week_num,
  visita = meta_micro$visit_num,
  micro_id = as.character(meta_micro[["External ID"]]),
  tejido_micro = as.character(meta_micro$biopsy_location),
  inflamacion_micro = as.character(meta_micro$is_inflamed),
  tipo_biopsia = NA_character_,
  clave_rna = NA_character_,
  rna_id = NA_character_,
  tejido_rna = NA_character_,
  inflamacion_rna = NA_character_,
  coincidencias = 0L,
  stringsAsFactors = FALSE
)


# Identify the linked RNA biopsy key.

for (i in seq_along(flora)) {
  filas <- which(!is.na(meta_micro[[flora[i]]]) &
                  as.character(meta_micro[[flora[i]]]) == parejas$micro_id)
  parejas$coincidencias[filas] <- parejas$coincidencias[filas] + 1L
  parejas$tipo_biopsia[filas] <- tipo[i]
  parejas$clave_rna[filas] <- as.character(meta_micro[[dna[i]]][filas])
}


# Match RNA records by participant, visit, week and biopsy key.

clave_tx <- sub("^[A-Z]SM", "SM-",
                toupper(as.character(meta_tx[["External ID"]])))
llave_micro <- paste(parejas$paciente, parejas$semana, parejas$visita,
                     toupper(trimws(parejas$clave_rna)), sep = "|")
llave_tx <- paste(meta_tx[["Participant ID"]], meta_tx$week_num,
                  meta_tx$visit_num, clave_tx, sep = "|")
indice <- match(llave_micro, llave_tx)

parejas$rna_id <- as.character(meta_tx[["External ID"]][indice])
parejas$tejido_rna <- as.character(meta_tx$biopsy_location[indice])
parejas$inflamacion_rna <- as.character(meta_tx$is_inflamed[indice])


# Validate candidate pairs and reject ambiguous or discordant records.

parejas$estado <- "OK"
parejas$estado[which(parejas$coincidencias != 1)] <- "CATEGORIA_AMBIGUA"
parejas$estado[which(parejas$estado == "OK" &
                      (is.na(parejas$paciente) | is.na(parejas$visita)))] <- "SIN_PACIENTE_O_VISITA"
parejas$estado[which(parejas$estado == "OK" & is.na(parejas$clave_rna))] <- "SIN_CLAVE_RNA"
parejas$estado[which(parejas$estado == "OK" & is.na(indice))] <- "SIN_RNA_EN_METADATA"

repetidas <- duplicated(llave_tx) | duplicated(llave_tx, fromLast = TRUE)
parejas$estado[which(parejas$estado == "OK" & repetidas[indice])] <- "RNA_AMBIGUO"

parejas$estado[which(parejas$estado == "OK" &
                      (is.na(parejas$tejido_micro) | is.na(parejas$tejido_rna)))] <- "SIN_TEJIDO"
parejas$estado[which(parejas$estado == "OK" &
                      tolower(trimws(parejas$tejido_micro)) !=
                      tolower(trimws(parejas$tejido_rna)))] <- "TEJIDO_DISTINTO"

diagnostico_rna <- as.character(meta_tx$diagnosis[indice])
parejas$estado[which(parejas$estado == "OK" &
                      (is.na(parejas$diagnostico) | is.na(diagnostico_rna)))] <- "SIN_DIAGNOSTICO"
parejas$estado[which(parejas$estado == "OK" &
                      parejas$diagnostico != diagnostico_rna)] <- "DIAGNOSTICO_DISTINTO"
parejas$estado[which(parejas$estado == "OK" &
                      !is.na(parejas$inflamacion_micro) &
                      !is.na(parejas$inflamacion_rna) &
                      parejas$inflamacion_micro != parejas$inflamacion_rna)] <- "INFLAMACION_DISTINTA"


# Check sample IDs against the omics matrices and prevent duplicated RNA use.

if (!all(c("#OTU ID", "taxonomy") %in% names(micro))) {
  stop("El TSV de microbioma debe contener '#OTU ID' y 'taxonomy'.")
}
if (anyDuplicated(names(micro)) > 0 || anyDuplicated(toupper(names(tx))) > 0) {
  stop("Hay nombres de columnas repetidos en una matriz.")
}
ids_micro <- names(micro)[!names(micro) %in% c("#OTU ID", "taxonomy")]
ids_tx <- names(tx)[-1]

parejas$estado[which(parejas$estado == "OK" &
                      !parejas$micro_id %in% ids_micro)] <- "16S_NO_EN_MATRIZ"
parejas$estado[which(parejas$estado == "OK" &
                      !toupper(parejas$rna_id) %in% toupper(ids_tx))] <- "RNA_NO_EN_MATRIZ"

candidatas_ok <- which(parejas$estado == "OK")
reutilizadas <- duplicated(parejas$rna_id[candidatas_ok]) |
                duplicated(parejas$rna_id[candidatas_ok], fromLast = TRUE)
parejas$estado[candidatas_ok[reutilizadas]] <- "RNA_REUTILIZADO"

validas <- parejas[which(parejas$estado == "OK"), , drop = FALSE]
if (nrow(validas) == 0) stop("No hay parejas válidas para integrar.")


# Reshape microbial profiles and aggregate identical taxonomies.

mat_micro <- as.matrix(micro[, ids_micro, drop = FALSE])
taxonomia <- as.character(micro$taxonomy)
sin_taxonomia <- which(is.na(taxonomia) | taxonomia == "")
taxonomia[sin_taxonomia] <- paste0("OTU_sin_taxonomia__",
                                  micro[["#OTU ID"]][sin_taxonomia])
mat_micro <- rowsum(mat_micro, group = taxonomia, reorder = TRUE)
mat_micro <- t(mat_micro[, validas$micro_id, drop = FALSE])
colnames(mat_micro) <- paste0("micro__", colnames(mat_micro))


# Reshape host transcriptomic profiles.

if (anyDuplicated(tx[[1]]) > 0) {
  stop("Hay identificadores de transcritos duplicados en host_tx_counts.tsv.")
}
posiciones_tx <- match(toupper(validas$rna_id), toupper(ids_tx))
mat_tx <- t(as.matrix(tx[, -1, drop = FALSE][, posiciones_tx, drop = FALSE]))
colnames(mat_tx) <- paste0("tx__", as.character(tx[[1]]))


# Combine matched profiles with metadata.

meta_final <- meta_tx[match(validas$rna_id, meta_tx[["External ID"]]), , drop = FALSE]
names(meta_final)[names(meta_final) == "External ID"] <- "External_ID_trans"
meta_final$External_ID_micro <- validas$micro_id
rownames(meta_final) <- NULL

df_all <- cbind(meta_final,
                as.data.frame(mat_tx, optional = TRUE),
                as.data.frame(mat_micro, optional = TRUE))


# Export pairing audit and integrated data.

write.csv(meta_clean, "results/01_integracion/meta_clean.csv",
          row.names = FALSE, na = "")
write.csv(parejas, "results/01_integracion/parejas_biopsias.csv",
          row.names = FALSE, na = "")
write.csv(df_all, "results/01_integracion/df_all_tx_micro.csv",
          row.names = FALSE, na = "")
