# Install missing dependencies. Run from R_pipeline in a new environment only.
cran <- c("knnmi", "igraph", "magick", "BiocManager")
missing_cran <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran)) install.packages(missing_cran, repos = "https://cloud.r-project.org")
bioc <- c("biomaRt", "clusterProfiler", "org.Hs.eg.db", "AnnotationDbi", "GO.db")
missing_bioc <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
