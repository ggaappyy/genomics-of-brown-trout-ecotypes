#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: pcangsd_fisher_concordance.R <common.tsv> <output-prefix> [top-fraction=0.001] [concordance-p=0.1]")
}

input_file <- args[1]
prefix <- args[2]
top_fraction <- if (length(args) >= 3L) as.numeric(args[3]) else 0.001
concordance_p <- if (length(args) >= 4L) as.numeric(args[4]) else 0.1

x <- fread(input_file)
pcols <- grep("_minP$", names(x), value = TRUE)
if (length(pcols) != 4L) warning("The dissertation analysis used four population pairs; found ", length(pcols))
for (col in pcols) x[, (col) := pmin(1, pmax(as.numeric(get(col)), 1e-300))]

stat <- -2 * rowSums(log(as.matrix(x[, ..pcols])))
x[, p_fisher := pchisq(stat, df = 2L * length(pcols), lower.tail = FALSE)]
x[, fisher_score := -log10(pmax(p_fisher, 1e-300))]
setorder(x, p_fisher, chr, pos)

n_top <- max(1L, ceiling(top_fraction * nrow(x)))
top <- x[seq_len(n_top)]
top[, concordant := rowSums(.SD < concordance_p) == length(pcols), .SDcols = pcols]

fwrite(x, paste0(prefix, ".all.tsv"), sep = "\t")
fwrite(top, paste0(prefix, ".top0p1pct.tsv"), sep = "\t")
fwrite(top[concordant == TRUE], paste0(prefix, ".top0p1pct.concordant.tsv"), sep = "\t")
message("Fisher top set: ", nrow(top), "; concordant at p < ", concordance_p, ": ", sum(top$concordant))

