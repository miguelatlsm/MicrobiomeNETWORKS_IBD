# Source data

The original analysis uses publicly available biopsy data from the Integrative Human Microbiome Project (iHMP/IBDMDB). The manuscript reports a download date of December 18, 2025. The associated BioProject is PRJNA398089.

Obtain the following three files and place them in `data/raw/` (relative to `R_pipeline`):

| Dataset | Source | Local filename expected by script 01 |
|---|---|---|
| Metadata | [hmp2_metadata_2018-08-20.csv](https://g-227ca.190ebd.75bc.data.globus.org/ibdmdb/metadata/hmp2_metadata_2018-08-20.csv) | `hmp2_metadata_2018-08-20.csv` |
| Biopsy 16S taxonomic profiles | [IBDMDB 16S products, 2018-01-08](https://ibdmdb.org/downloads/html/products_16s_2018-01-08.html) | `taxonomic_profiles.tsv` |
| Host transcriptome counts | [IBDMDB host transcriptomics products](https://ibdmdb.org/downloads/html/products_HMP2_HTX.html) | `host_tx_counts.tsv` |

Use the versions corresponding to the analysis and decompress the `.tsv.gz` files before running script 01. The script expects tab-delimited text, not compressed paths. Do not substitute stool or other microbiome profiles for the biopsy input. Preserve original headers and identifiers.

Raw files and patient-level derived matrices are not packaged. The project does not redistribute participant-level data. Refer to the IBDMDB data access and usage policies. The URLs are those recorded in the manuscript; their current availability and exact raw-file checksums were not independently tested here.

Script 03 retrieves annotations from `https://sep2025.archive.ensembl.org`. Script 12 uses the local human GO annotation database. Record exact annotation versions to reproduce the original results.
