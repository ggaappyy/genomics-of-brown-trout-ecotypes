#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5L) stop("Usage: compare_baypass_runs.R <output-prefix> <threshold> <run1> <run2> <run3>")
prefix <- args[1]
threshold <- as.numeric(args[2])
files <- args[3:5]

runs <- lapply(seq_along(files), function(i) {
  x <- fread(files[i])
  if (!all(c("MRK", "C2") %in% names(x))) stop("Expected MRK and C2 in ", files[i])
  x <- x[, .(MRK = as.integer(MRK), C2 = as.numeric(C2))]
  setnames(x, "C2", paste0("C2_run", i))
  x
})
x <- Reduce(function(a, b) merge(a, b, by = "MRK", all = FALSE), runs)
c2cols <- paste0("C2_run", 1:3)
x[, n_runs_above := rowSums(.SD >= threshold), .SDcols = c2cols]
x[, mean_C2 := rowMeans(.SD), .SDcols = c2cols]
x[, sd_C2 := apply(.SD, 1L, sd), .SDcols = c2cols]
fwrite(x, paste0(prefix, ".per_marker.tsv"), sep = "\t")
fwrite(x[n_runs_above >= 2L], paste0(prefix, ".consensus_2of3.tsv"), sep = "\t")
write.table(cor(x[, ..c2cols], use = "pairwise.complete.obs"), paste0(prefix, ".correlation.tsv"), sep = "\t", quote = FALSE)

