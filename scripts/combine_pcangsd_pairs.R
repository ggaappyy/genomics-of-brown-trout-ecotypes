#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5L || length(args) %% 2L == 0L) {
  stop("Usage: combine_pcangsd_pairs.R <output.tsv> <tag1> <mapped1.tsv> <tag2> <mapped2.tsv> [...]")
}

output_file <- args[1]
tags <- args[seq(2L, length(args), by = 2L)]
files <- args[seq(3L, length(args), by = 2L)]

tables <- Map(function(tag, file) {
  x <- fread(file)
  if (!all(c("chr", "pos", "minP") %in% names(x))) stop("Invalid mapped file: ", file)
  x <- x[, .(chr = as.character(chr), pos = as.numeric(pos), minP = as.numeric(minP))]
  setnames(x, "minP", paste0(tag, "_minP"))
  setkey(x, chr, pos)
  x
}, tags, files)

common <- Reduce(function(x, y) merge(x, y, by = c("chr", "pos"), all = FALSE), tables)
setorder(common, chr, pos)
fwrite(common, output_file, sep = "\t")
message("SNPs present in every pair: ", nrow(common))
