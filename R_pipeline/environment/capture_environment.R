# Capture the environment used for the analysis; do not install or update packages.
packages <- c("biomaRt", "knnmi", "igraph", "clusterProfiler", "org.Hs.eg.db",
              "AnnotationDbi", "GO.db", "magick", "BiocManager")
installed <- installed.packages()
versions <- data.frame(Package = packages, Version = NA_character_, stringsAsFactors = FALSE)
versions$Version <- installed[match(packages, installed[, "Package"]), "Version"]
write.csv(versions, "environment/package_versions.csv", row.names = FALSE)
for (pkg in packages) {
  if (requireNamespace(pkg, quietly = TRUE)) loadNamespace(pkg)
}
writeLines(capture.output(sessionInfo()), "environment/sessionInfo.txt")
if (requireNamespace("AnnotationDbi", quietly = TRUE) && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  write.csv(AnnotationDbi::metadata(org.Hs.eg.db::org.Hs.eg.db),
            "environment/org.Hs.eg.db_metadata.csv", row.names = FALSE)
}
if (requireNamespace("AnnotationDbi", quietly = TRUE) && requireNamespace("GO.db", quietly = TRUE)) {
  write.csv(AnnotationDbi::metadata(GO.db::GO.db),
            "environment/GO.db_metadata.csv", row.names = FALSE)
}
