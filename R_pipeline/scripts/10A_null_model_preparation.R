# LORE 10A | Null Model Preparation
# Permute complete RNA profiles among patients within each original subset while keeping microbial profiles fixed.
# Input: 05 combinations.
# Output: results/10_recto_modelo_nulo/<diagnosis>/permutaciones.
# Run from the R_pipeline directory. Original internal file and column names are retained.


# Set permutation seed, run count and paths.
semilla <- 2026L
n_corridas <- 100L
diagnosticos <- c("CD", "UC", "nonIBD")
archivo_cohortes <- "results/05_recto_cohortes/05_combinaciones.csv"
salida <- "results/10_recto_modelo_nulo"
dir.create(salida, recursive = TRUE, showWarnings = FALSE)

combinaciones <- read.csv(archivo_cohortes, stringsAsFactors = FALSE)


# Permute RNA assignments within each original patient subset.
for (d in seq_along(diagnosticos)) {
  diagnostico <- diagnosticos[d]
  carpeta <- file.path(salida, diagnostico, "permutaciones")
  dir.create(carpeta, recursive = TRUE, showWarnings = FALSE)
  for (r in seq_len(n_corridas)) {
    archivo <- file.path(carpeta, sprintf("permutacion_%04d.csv", r))
    if (file.exists(archivo)) next
    seleccion <- combinaciones[combinaciones$diagnostico == diagnostico &
                                combinaciones$etapa == "submuestra" &
                                combinaciones$repeticion == r, ]
    set.seed(semilla + d * 10000L + r)
    orden <- sample.int(nrow(seleccion))
    permutacion <- data.frame(
      diagnostico = diagnostico,
      repeticion = r,
      paciente = seleccion$paciente,
      micro_id = seleccion$micro_id,
      rna_id_original = seleccion$rna_id,
      rna_id_permutado = seleccion$rna_id[orden],
      stringsAsFactors = FALSE)
    write.csv(permutacion, archivo, row.names = FALSE)
  }
}
