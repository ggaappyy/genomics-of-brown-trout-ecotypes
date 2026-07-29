#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("Usage: prepare_biomart_regions.R <chr-pos.tsv> <output.txt> [padding-bp=0]")
x <- fread(args[1])
pad <- if (length(args) >= 3L) as.numeric(args[3]) else 0
if (!all(c("chr", "pos") %in% names(x))) stop("Input requires chr and pos")
chr <- sub("^chr0*", "", as.character(x$chr), ignore.case = TRUE)
start <- pmax(1, as.numeric(x$pos) - pad)
end <- as.numeric(x$pos) + pad
writeLines(paste(chr, start, end, sep = ":"), args[2])

