# Analysis scripts

Run all modules from `R_pipeline`. The filenames are in English; existing internal data labels and paths are preserved. The order below is intentional: 09 precedes 08B, and 13 is optional. Modules 08, 09, 10C and 14 also export exploratory plots; the final manuscript figures are identified in the results README.

| Script | Main inputs | Main outputs (under `results/`) |
|---|---|---|
| [01_data_integration.R](01_data_integration.R) | Raw metadata, taxonomic and host count tables | `meta_clean.csv`, `parejas_biopsias.csv`, `df_all_tx_micro.csv` in `01_integracion`. |
| [02_quality_control.R](02_quality_control.R) | 01 integrated matrix and pairing audit | `02_qc/02_qc_descriptivo.csv`. Descriptive only; no samples removed. Module 05 checks the normalized matrix directly. |
| [03_protein_coding_genes.R](03_protein_coding_genes.R) | 01 integrated matrix; Ensembl September 2025 archive | `03_biomart/03_anotacion_genes.csv`, `03_resumen_biomart.csv`, `03_matriz_protein_coding.csv`. |
| [04_normalization.R](04_normalization.R) | 01 unfiltered matrix; 03 protein coding matrix | `04_normalizacion/04_matriz_normalizada_minima.csv`. RNA CPM uses the original library denominator. |
| [05_patient_subsampling.R](05_patient_subsampling.R) | 04 normalized matrix | `05_recto_cohortes/05_cohortes.csv`, `05_combinaciones.csv`, `05_resumen.csv`. |
| [06_mutual_information.R](06_mutual_information.R) | 04 matrix; 05 combinations | `06_recto_MI/<diagnosis>/{completa,submuestra}/por_corrida/` edge/control CSVs and `mi_completa/` RDS matrices. Full reference run = 0000; subsets = 0001–0100. |
| [07_consensus_networks.R](07_consensus_networks.R) | 06 edge files | `07_recto_estabilidad/7_aristas_consenso_<diagnosis>.csv`, `7_aristas_recurrencia_<diagnosis>.csv`, `7_comparaciones.csv`, `7_resumen.csv`, `7_exploracion_recurrencia.csv`. |
| [08_network_metrics.R](08_network_metrics.R) | 06 full reference edges and 07 consensus/stability | `08_recto_tablas_figuras/8_red_<type>_<diagnosis>.graphml`, `8_tabla_1_metricas_redes.csv`, `8_nodos_grados.csv`, `8_tabla_2_cambios_grado.csv` and exploratory figures. |
| [08A_topological_sensitivity.R](08A_topological_sensitivity.R) | 06 reference/subset edges and controls; 07 Jaccard comparisons | `08_recto_tablas_figuras/8_topologia_por_red.csv`, `8_resumen_topologico.csv`, final `FIG_8_Jaccard.pdf/png`. Run after 08 to replace its earlier Jaccard plot. |
| [09_latapy_redundancy.R](09_latapy_redundancy.R) | 08 reference and consensus GraphML | `09_recto_redundancia/9_redundancia_por_nodo.csv`, `9_distribucion_redundancia.csv` and exploratory plots. Redundancy is undefined for degree < 2. |
| [08B_network_figures.R](08B_network_figures.R) | 06 full reference edges; 07 consensus; 09 node redundancy | `08_recto_tablas_figuras/` final Figures 3–5, S2–S3 and supporting CSV files. The final magick block joins individual S2 PNGs; it expects these files even if supplementary generation is disabled. |
| [10A_null_model_preparation.R](10A_null_model_preparation.R) | 05 combinations | `10_recto_modelo_nulo/<diagnosis>/permutaciones/permutacion_XXXX.csv`. RNA profiles are shuffled only within the current subset. |
| [10B_null_mutual_information.R](10B_null_mutual_information.R) | 04 matrix, 07 consensus candidates and 10A permutations | `10_recto_modelo_nulo/<diagnosis>/aristas_nulas/`, `mi_candidatas_nulas/` and `mi_completa_nula/` if enabled. |
| [10C_null_model_comparison.R](10C_null_model_comparison.R) | 06 full observed MI matrices; 07 consensus; 10B null edges/candidate MI | `10_recto_modelo_nulo/<diagnosis>/10_comparacion_consenso_nulo.csv`, `10_recurrencia_nula_todas.csv`, `10_aristas_consenso_nulo.csv` and combined `10_resumen_comparacion.csv`. |
| [10D_null_model_summary.R](10D_null_model_summary.R) | 10C edge comparisons and 07 consensus | `10D_resumen_final/10D_tabla_maestra_aristas.csv`, `10D_tabla_maestra_nodos_grados.csv`, `10D_tabla_1_resumen_final.csv` and Figure 2. |
| [11_gene_neighborhoods.R](11_gene_neighborhoods.R) | 04 normalized matrix and 07 consensus | `11_listas_GO/11_universo_genes_evaluados.csv`, `11_resumen.csv`, `11_conteo_genes_todos.csv` and `<diagnosis>/11_genes_por_microorganismo.csv`. |
| [12_GO_enrichment.R](12_GO_enrichment.R) | 11 GO gene lists and measured gene universe | `12_enriquecimiento_GO/12_GO_todos.csv`, `12_GO_significativos.csv`, `12_manifest_REVIGO.csv`, `12_universo_GO_anotado.csv`, summary/control tables and `<diagnosis>/REVIGO/*.txt`. |
| [optional/13_REVIGO_validation.R](optional/13_REVIGO_validation.R) | 12 manifest, significant GO, TXT input lists and archived TSV files | `13_validacion_REVIGO/` audit tables. This module contains study-specific obsolete GO mappings and expects 71 lists. Not consumed by 14. |
| [14_functional_networks.R](14_functional_networks.R) | 12 manifest and original REVIGO TSV files | `14_red_funcional/14_asociaciones_funcionales.csv`, `14_detalle_REVIGO.csv`, `14_metricas_nodos.csv`, `14_resumen_redes_funcionales.csv`, per-diagnosis edges, nodes and GraphML. |
| [14B_functional_figures.R](14B_functional_figures.R) | 14 per-diagnosis edges and node metrics | `14_red_funcional/` final Figures 6–8 and `14_grado_microorganismos_funcional.csv` (Table S6). |

The cohort and network files generated by scripts are intermediate results. Do not rename their columns or files: later modules depend on them. The translated publication CSVs are supplied separately in the supplementary archive.

The analysis uses fixed seeds as defined in the original scripts. Package versions, the R version, locale and annotation databases should be recorded before attempting exact reproduction.
