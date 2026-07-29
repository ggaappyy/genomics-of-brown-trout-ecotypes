#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: ohana_bic.R <models.tsv> <output.tsv>")
x <- fread(args[1])
required <- c("pair", "K", "LL", "n_snps", "n_individuals")
if (!all(required %in% names(x))) stop("Input columns: ", paste(required, collapse = ", "))
x[, parameters := n_individuals * (K - 1)]
x[, BIC := -2 * LL + parameters * log(n_snps)]
x[, selected := BIC == min(BIC), by = pair]
setorder(x, pair, K)
fwrite(x, args[2], sep = "\t")

