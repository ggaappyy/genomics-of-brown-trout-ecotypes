#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: map_pcangsd_selection.R <mafs.gz> <sites-mask> <selection> <output.tsv>")
}

mafs_file <- args[1]
mask_file <- args[2]
selection_file <- args[3]
output_file <- args[4]

mafs <- fread(cmd = paste("gzip -dc", shQuote(mafs_file)))
if (ncol(mafs) < 2L) stop("MAF file must contain chromosome and position columns")
coords <- mafs[, .(chr = as.character(mafs[[1]]), pos = as.numeric(mafs[[2]]))]

mask <- scan(mask_file, what = integer(), quiet = TRUE)
if (length(mask) != nrow(coords)) {
  stop("PCAngsd sites mask and ANGSD MAF table have different lengths")
}
coords <- coords[mask != 0L]

selection <- fread(selection_file, header = FALSE)
if (nrow(selection) != nrow(coords)) {
  stop("Selection table and retained coordinate table have different lengths")
}

selection_matrix <- as.matrix(selection)
storage.mode(selection_matrix) <- "double"
pvalues <- matrix(
  pchisq(selection_matrix, df = 1, lower.tail = FALSE),
  nrow = nrow(selection_matrix),
  ncol = ncol(selection_matrix)
)

out <- copy(coords)
out[, minP := apply(pvalues, 1L, min, na.rm = TRUE)]
out[, bestPC := max.col(-pvalues, ties.method = "first")]
out[, neglog10 := -log10(pmax(minP, 1e-300))]
fwrite(out, output_file, sep = "\t")
