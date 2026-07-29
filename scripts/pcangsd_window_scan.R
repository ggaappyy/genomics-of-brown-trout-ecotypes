#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) {
  stop(
    "Usage: pcangsd_window_scan.R <input.tsv> <output.tsv> ",
    "<window_bp> <step_bp> <top_fraction> <minimum_snps>"
  )
}

input_file <- args[[1]]
output_file <- args[[2]]
window_bp <- as.integer(args[[3]])
step_bp <- as.integer(args[[4]])
top_fraction <- as.numeric(args[[5]])
minimum_snps <- as.integer(args[[6]])

if (!is.finite(window_bp) || window_bp <= 0) stop("window_bp must be positive")
if (!is.finite(step_bp) || step_bp <= 0) stop("step_bp must be positive")
if (!is.finite(top_fraction) || top_fraction <= 0 || top_fraction >= 1) {
  stop("top_fraction must be between 0 and 1")
}
if (!is.finite(minimum_snps) || minimum_snps < 1) stop("minimum_snps must be >= 1")

sites <- fread(input_file)
required <- c("chr", "pos", "minP")
if (!all(required %in% names(sites))) {
  stop("Input must contain columns: ", paste(required, collapse = ", "))
}

sites[, chr := as.character(chr)]
sites[, pos := as.numeric(pos)]
sites[, p := as.numeric(minP)]
sites <- sites[is.finite(pos) & is.finite(p) & p > 0 & p <= 1]
sites[p < 1e-300, p := 1e-300]
sites[, score := -log10(p)]
setorder(sites, chr, pos)

rank_cutoff <- max(1L, ceiling(top_fraction * nrow(sites)))
p_cutoff <- sites[order(p)][rank_cutoff, p]
sites[, is_outlier := p <= p_cutoff]

windows <- sites[, {
  starts <- seq(0, max(pos), by = step_bp)
  rbindlist(lapply(starts, function(start) {
    selected <- which(pos >= start & pos < start + window_bp)
    if (length(selected) < minimum_snps) return(NULL)
    data.table(
      window_start = start,
      window_end = start + window_bp,
      n_snps = length(selected),
      max_score = max(score[selected]),
      mean_score = mean(score[selected]),
      outlier_n = sum(is_outlier[selected])
    )
  }))
}, by = chr]

setorder(windows, chr, window_start)
fwrite(windows, output_file, sep = "\t")
message("Wrote ", nrow(windows), " windows to ", output_file)
message("SNP outlier p-value cutoff: ", format(p_cutoff, scientific = TRUE))

