# Microbiome-gene networks for the study of inflammatory bowel disease

## R analysis workflow — version 2.0 (manuscript revision)

This directory contains the R workflow used for the revised analysis of microbiome and host gene association networks in inflammatory bowel disease (IBD). It uses paired rectal biopsy 16S rRNA and host transcriptomic profiles from the IBD Multi-omics Database (IBDMDB), with separate analyses for nonIBD, Crohn's disease (CD) and ulcerative colitis (UC).

The workflow includes data integration, normalization, mutual information (MI) estimation, patient subsampling, consensus networks, a permutation-based null model, network metrics, GO enrichment and functional networks. The original Python analysis belongs to the first submitted version of the manuscript and is not required to run this R workflow.

### Analysis parameters

- One valid rectal biopsy pair per participant; full reference cohorts: nonIBD 22, CD 31, UC 17.
- 100 distinct patient subsets per diagnosis, approximately 80% of the respective cohort (18, 25 and 14 patients).
- Continuous MI estimated with `knnmi::mutual_inf_cc`, k = 3. Constant features are excluded within each reconstruction. Negative estimates are set to zero. Edges at or above the 99.5th percentile are retained (including ties).
- Consensus edges appear in at least 70 of the 100 observed subsets. Presence in the full reference is not required.
- One permutation of complete RNA profiles within each corresponding subset; the microbial profiles remain fixed. The same MI and recurrence criteria are applied to the null model. Z scores are descriptive, not p values.
- Functional analysis uses GO Biological Process (BP) and Molecular Function (MF) enrichment of consensus gene neighborhoods, followed by manual REVIGO semantic reduction. The resulting edges represent functional associations, not direct MI or causal regulation.

### Requirements

The revised manuscript reports R 4.5.3. Exact versions of the installed R packages and local annotation databases still need to be captured from the original analysis environment. See [environment](environment/README.md) for installation and version reporting. The workflow uses base R, `biomaRt`, `knnmi`, `igraph`, `clusterProfiler`, `org.Hs.eg.db`, `AnnotationDbi` and `magick`; `GO.db` is recorded for annotation provenance. Internet access is needed for the Ensembl archive and package installation. The original data are not distributed here; see [data download instructions](data/README.md).

### Run the workflow

Open RStudio with **R_pipeline** as the working directory, not its `scripts` directory. For example:

```r
setwd("C:/path/to/MicrobiomeNETWORKS_IBD/R_pipeline")
source("scripts/01_data_integration.R")
```

Alternatively, run `Rscript scripts/01_data_integration.R` from the `R_pipeline` directory in a terminal. Install missing dependencies first, if needed, using `Rscript environment/install_dependencies.R`. Run modules in the order below, ideally in separate R sessions. All input and output paths are relative to this directory; the original internal Spanish filenames, column names and values are retained for compatibility.

| Order | Module | Purpose |
|---|---|---|
| 1–7 | 01, 02, 03, 04, 05, 06, 07 | Pair samples, describe QC, annotate genes, normalize, choose patients, estimate MI, build consensus |
| 8 | 08 | Reference and consensus graph metrics |
| 9 | 08A | Topological sensitivity (Table S2) and final Jaccard plot (Figure S1) |
| 10 | 09 | Latapy redundancy of the reference and consensus networks |
| 11 | 08B | Final consensus and reference figures (Figures 3–5, S2–S3) |
| 12–15 | 10A, 10B, 10C, 10D | Permutations, null MI, observed/null comparisons and Figure 2 |
| 16–17 | 11, 12 | Gene neighborhoods and GO enrichment |
| Manual | REVIGO | Use the archived results or repeat the documented manual reduction; see [REVIGO README](results/12B_revigo_manual/README.md) |
| Optional | 13 | Audit REVIGO files; not required by 14 |
| 18–19 | 14, 14B | Functional networks, final figures (Figures 6–8) and Table S6 |

For a full description of every module and its main input/output files, see [scripts/README.md](scripts/README.md). See [results/README.md](results/README.md) for the result folders and the manuscript figure filenames.

The MI modules can be computationally expensive and produce many large RDS files. Keep `guardar_mi <- TRUE` in 06: 10C requires the full observed MI matrices. Module 10B retains its original `guardar_mi_completa <- TRUE` default. Do not mix existing run outputs from different inputs or parameter settings: 06, 10A and 10B skip already completed runs. Use a separate working copy for a fresh analysis.

### Reproduce the functional networks from archived REVIGO results

The 71 original REVIGO TSV files, original manifest and archived significant GO table are included at the paths required by the workflow. The GO input TXT files have been reconstructed from the archived significant GO table, not supplied as the original TXT downloads. These inputs support the optional audit. To regenerate the functional networks and figures directly, from `R_pipeline` run:

```r
source("scripts/14_functional_networks.R")
source("scripts/14B_functional_figures.R")
```

The manifest must correspond exactly to the TSV files. Do not overwrite it with a new enrichment run and reuse old TSV files without checking their correspondence. See the REVIGO README for details.

### Supplementary results

The [supplementary data package](supplementary/Supplementary_Data.zip) contains the manuscript supplementary document, eight English-language CSV files, six GraphML networks and a README. These are publication-oriented copies of the results; the R scripts retain their original output schema. The full reference graphs are generated by module 08. They are not included as precomputed files in this package.

### Citation and versioning

Associated manuscript: *Microbiome-gene networks for the study of inflammatory bowel disease*, Lorena Patricia Mora-Flores, Miguel Atl Silva Magaña, Enrique Hernández-Lemus and Guillermo de Anda-Jáuregui. Cite the final article and the DOI of the archived R release when available. The earlier Zenodo deposit (https://doi.org/10.5281/zenodo.20043566) refers to the originally submitted analysis, not this R revision. No new DOI is assigned in this package.

### Code preparation

The R scripts retain the original analysis instructions, parameters and internal outputs. Comments have been shortened and translated; local absolute `setwd()` calls have been removed. Module 08A restores the earlier final Jaccard and topological sensitivity blocks that were absent from the latest uploaded 08. The repeated identical plotting block in 10D is included once. Module 13 is kept in `scripts/optional`. See [source audit](scripts/source_audit.csv) and [validation notes](VALIDATION.md). Exact computational reproduction has not been tested in this packaging environment because R is unavailable.
