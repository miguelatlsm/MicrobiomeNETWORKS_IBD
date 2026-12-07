# R environment

The revised manuscript reports R 4.5.3. The original `sessionInfo()` and exact package/database version files were not supplied in this packaging step. No exact version numbers have been invented. For faithful reproduction, use the original environment and capture its metadata before installing or updating anything.

Run the following from `R_pipeline` in the same R installation used for the analysis:

```r
source("environment/capture_environment.R")
```

This writes `sessionInfo.txt`, `package_versions.csv`, `org.Hs.eg.db_metadata.csv` and `GO.db_metadata.csv` to `environment/`. Commit these files after checking that they describe the original analysis environment. They record the R version, platform, locale, installed direct dependencies, and annotation sources. They are not a dependency lockfile.

For a new installation, run `Rscript environment/install_dependencies.R` from `R_pipeline`. It installs only missing packages from CRAN and Bioconductor. This helper does not pin versions and is not a replacement for the original version records. The `magick` R package may require system ImageMagick libraries, and Bioconductor compatibility depends on the R version. `biomaRt` requires internet access to the September 2025 Ensembl archive. Optional audit uses base R and tools.

Do not update annotation databases in the original environment before recording their versions.
