# Archived enrichment inputs for REVIGO

The files `12_manifest_REVIGO.csv` and `12_GO_significativos.csv` are copies of the results previously supplied for the revised analysis (71 lists, 1,087 significant GO rows). They use the original internal schema and paths.

The 71 files in `<diagnosis>/REVIGO/` were reconstructed from that significant GO table, by diagnosis, microorganism and ontology, with one GO ID and its original saved BH-adjusted p value per line. Their GO counts agree with the manifest. They reproduce the saved values, but are not claimed to be the original input TXT files byte for byte.

These archives are included to allow module 14 to run directly and to support the optional module 13 audit. Module 12 will overwrite these snapshots and regenerate input lists when executed. Work in a separate copy of this directory if repeating the enrichment; do not use new lists with old manual TSV files without checking correspondence. The original files can be restored from the versioned repository.
