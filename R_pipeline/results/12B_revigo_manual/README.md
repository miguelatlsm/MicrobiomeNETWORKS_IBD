# Manual REVIGO results

These are the original 71 TSV files downloaded from REVIGO for the revised analysis. They are preserved byte for byte from the archive supplied by the authors. Directory and file names are unchanged: CD (25 files), UC (24 files) and nonIBD (22 files).

The input manifest is `../12_enriquecimiento_GO/12_manifest_REVIGO.csv`. It links each input list to its diagnosis, microbial taxon and GO ontology. The file names alone do not identify the microorganism across diagnoses.

## Procedure

1. Module 12 exports significant GO identifiers and BH-adjusted p values as two-column tab-delimited TXT files, one per microorganism and ontology with significant terms. These lists are submitted individually to [REVIGO](https://revigo.irb.hr/).
2. The manuscript specifies SimRel semantic similarity. The original audit script records a similarity threshold of 0.7. The authors recall this setting, but the exact web options (including the GO frequency database/species and software/data version) are not independently recoverable from these TSV files. Use the archived downloads for exact reproduction of the manual step rather than relying on a current web run.
3. Original downloads use the input basename followed by `_raw.tsv`. Save each under `results/12B_revigo_manual/<diagnosis>/`.
4. Module 14 reads the manifest and the TSV files directly. It retains terms with `Representative = null`, not an additional dispensability cutoff; duplicate associations are removed by diagnosis, microorganism and GO ID. The optional 13 script audits the input and output correspondence but is not required to build networks.

The packaged manifest and significant GO table are archived snapshots. The input TXT lists have been reconstructed from the original significant GO CSV and are identified as reconstructed (not original TXT byte copies). The original TSV files must not be edited or retranslated. If running GO enrichment again, confirm that each new manifest row and list corresponds to the archived TSV before reuse; otherwise repeat the manual step and keep the new downloads separately.

## Archive checks

All 71 extracted files match the CRC and size recorded in the supplied RAR. The 71 filenames match the archived manifest one to one. Reading the representative field and deduplicating as module 14 does yields 217 nonIBD, 209 CD and 211 UC associations (637 total). See `SHA256SUMS.txt` for file hashes.
