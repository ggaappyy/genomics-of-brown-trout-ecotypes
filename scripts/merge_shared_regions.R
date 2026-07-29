#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) stop("Usage: merge_shared_regions.R <shared-snps.tsv> <regions.tsv> <max-gap-bp> [snps-ranked.tsv]")
x <- fread(args[1])
gap <- as.numeric(args[3])
if (!all(c("chr", "pos") %in% names(x))) stop("Input requires chr and pos")
setorder(x, chr, pos)
x[, region_id := cumsum(.I == 1L | chr != shift(chr) | pos - shift(pos) > gap)]
regions <- x[, .(
  chr = first(chr), start = min(pos), end = max(pos), n_snps = .N,
  lead_pos = pos[which.max(if ("combined_score" %in% names(.SD)) combined_score else rep(0, .N))],
  max_combined_score = if ("combined_score" %in% names(.SD)) max(combined_score) else NA_real_
), by = region_id]
fwrite(regions, args[2], sep = "\t")
if (length(args) >= 4L) fwrite(x, args[4], sep = "\t")
message("Shared SNPs: ", nrow(x), "; merged regions: ", nrow(regions))

