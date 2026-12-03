# Castillo 2023 Visium Seurat objects -> plain files (MTX + CSV) that Python turns into AnnData.
# Usage: Rscript scripts/export_castillo_seurat.R <input.RDS> <out_dir>
suppressMessages({library(Seurat); library(Matrix)})
args <- commandArgs(TRUE); inp <- args[1]; out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
x <- readRDS(inp)
if (!inherits(x, "Seurat")) {           # a list of per-sample Seurat objects
  cat("list of", length(x), "objects; merging\n")
  x <- if (length(x) > 1) merge(x[[1]], x[-1]) else x[[1]]
}
DefaultAssay(x) <- "Spatial"
m <- tryCatch(LayerData(x, assay = "Spatial", layer = "counts"), error = function(e) GetAssayData(x, assay = "Spatial", slot = "counts"))
writeMM(m, file.path(out, "counts.mtx"))
writeLines(rownames(m), file.path(out, "genes.tsv"))
writeLines(colnames(m), file.path(out, "barcodes.tsv"))
write.csv(x@meta.data, file.path(out, "meta.csv"))
co <- do.call(rbind, lapply(seq_along(x@images), function(i) {
  img <- x@images[[i]]; c <- GetTissueCoordinates(img)
  if (!"cell" %in% colnames(c)) c$cell <- rownames(c)
  sf <- tryCatch(ScaleFactors(img), error = function(e) NULL)
  data.frame(cell = c$cell, row = c[[1]], col = c[[2]], image = names(x@images)[i], image_index = i,
             spot_diameter_fullres = if (!is.null(sf)) sf$spot else NA, lowres = if (!is.null(sf)) sf$lowres else NA)
}))
write.csv(co, file.path(out, "coords.csv"), row.names = FALSE)
if ("predictions_travis_data" %in% Assays(x)) {
  p <- as.matrix(tryCatch(LayerData(x, assay = "predictions_travis_data", layer = "data"),
                          error = function(e) GetAssayData(x, assay = "predictions_travis_data")))
  write.csv(t(p), file.path(out, "predictions.csv"))
}
cat("done", ncol(m), "spots", nrow(m), "genes\n")
