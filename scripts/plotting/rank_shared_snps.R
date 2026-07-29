#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

# input files
pcangsd_file <- "/data1/home/gasperr/Intersect_BayPass_PCAngsd/All_SNPs/common.fisher.top0p1pct.tsv"
baypass_file <- "/data1/home/gasperr/Intersect_BayPass_PCAngsd/All_SNPs/c2_8pops_POD_hits_999.tsv"

# read
pca <- fread(pcangsd_file)
bay <- fread(baypass_file)

# keep needed columns
bay <- bay[, .(chr, pos, baypass_score=`log10(1/pval)`)]
pca <- pca[, .(chr, pos, fisher_score=score)]

# merge SNPs present in BOTH methods
dt <- merge(pca, bay, by=c("chr","pos"))

# combined score
dt[, combined_score := fisher_score + baypass_score]

# rank
setorder(dt, -combined_score)

# save
outfile <- "/data1/home/gasperr/Intersect_BayPass_PCAngsd/All_SNPs/shared_ranked_snps_0p1pct_999.tsv"
fwrite(dt, outfile, sep="\t")

cat("Shared SNPs:", nrow(dt), "\n")
cat("Output written to:", outfile, "\n")
