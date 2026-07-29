#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop(
    "Usage: prepare_baypass_counts.R <manifest.tsv> <counts.out> ",
    "<map.tsv> <contrast.out>"
  )
}

manifest_file <- args[[1]]
counts_file <- args[[2]]
map_file <- args[[3]]
contrast_file <- args[[4]]

manifest <- fread(manifest_file)
required_manifest <- c("population_id", "ecotype", "mafs_file")
if (!all(required_manifest %in% names(manifest))) {
  stop("Manifest must contain: ", paste(required_manifest, collapse = ", "))
}
if (anyDuplicated(manifest$population_id)) stop("population_id values must be unique")
if (!all(manifest$ecotype %in% c("lake", "stream"))) {
  stop("ecotype values must be lake or stream")
}

read_mafs <- function(path, population_id) {
  x <- fread(path)
  required <- c("chromo", "position", "knownEM", "nInd")
  if (!all(required %in% names(x))) {
    stop(population_id, " MAF file must contain: ", paste(required, collapse = ", "))
  }
  x[, key := paste(chromo, position, sep = ":")]
  if (anyDuplicated(x$key)) stop(population_id, " contains duplicated coordinates")
  x[, .(
    key,
    chr = as.character(chromo),
    pos = as.numeric(position),
    maf = as.numeric(knownEM),
    nchr = 2L * as.integer(nInd)
  )]
}

populations <- Map(read_mafs, manifest$mafs_file, manifest$population_id)
common_keys <- Reduce(intersect, lapply(populations, function(x) x$key))
if (length(common_keys) == 0) stop("No common coordinates across population MAF files")

populations <- lapply(populations, function(x) x[match(common_keys, key)])
coordinates <- populations[[1]][, .(chr, pos)]

counts <- do.call(cbind, lapply(populations, function(x) {
  if (any(!is.finite(x$maf)) || any(x$maf < 0 | x$maf > 1)) stop("Invalid MAF value")
  if (any(!is.finite(x$nchr)) || any(x$nchr < 1)) stop("Invalid chromosome count")
  alternative <- as.integer(round(x$maf * x$nchr))
  alternative <- pmax(0L, pmin(alternative, x$nchr))
  reference <- as.integer(x$nchr - alternative)
  cbind(reference, alternative)
}))

write.table(
  counts,
  counts_file,
  quote = FALSE,
  sep = " ",
  row.names = FALSE,
  col.names = FALSE
)
fwrite(coordinates, map_file, sep = "\t")

contrast <- ifelse(manifest$ecotype == "lake", 1L, -1L)
write.table(
  t(contrast),
  contrast_file,
  quote = FALSE,
  sep = " ",
  row.names = FALSE,
  col.names = FALSE
)

message("Population order: ", paste(manifest$population_id, collapse = ", "))
message("Wrote ", length(common_keys), " shared SNPs")
message("WARNING: counts are reconstructed by rounding MAF * 2*nInd; document this assumption")

