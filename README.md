# Microbiome-gene networks for the study of inflammatory bowel disease

This repository contains the computational workflows used to integrate microbiome and host transcriptomic data and study bipartite association networks in inflammatory bowel disease (IBD).

The analyses compare Crohn's disease (CD), ulcerative colitis (UC) and nonIBD samples from the IBD Multi-omics Database (IBDMDB).

## Analysis workflows

| Version | Description | Code and documentation |
| --- | --- | --- |
| 1.0 | Original analysis used for the first manuscript submission, mainly implemented in Python. | [Original workflow](Python_pipeline/) · [Release v1.0.0](https://github.com/miguelatlsm/MicrobiomeNETWORKS_IBD/releases/tag/v1.0.0) |
| 2.0 | Revised analysis implemented in R, including patient subsampling, consensus networks, a permutation-based null model and functional networks. | [Revised R workflow](R_pipeline/README.md) |

The revised R workflow is independent of the original analysis. Its directory contains the scripts, data download instructions, computational requirements, archived REVIGO results and supplementary data.

## Reproducing the revised analysis

See the [R workflow documentation](R_pipeline/README.md) for the analysis parameters, execution order and input and output files. The [environment documentation](R_pipeline/environment/README.md) describes the software requirements.

## Supplementary material

The [supplementary data package](R_pipeline/supplementary/Supplementary_Data.zip) includes the supplementary document, tables and GraphML networks for the revised manuscript.

## Data availability and citation

The original study data are available through [IBDMDB](https://ibdmdb.org/). The original computational analysis is archived at [Zenodo](https://doi.org/10.5281/zenodo.20043566). The archive DOI for the revised R workflow will be provided when the revised release is deposited.

Associated manuscript: *Microbiome-gene networks for the study of inflammatory bowel disease*.
