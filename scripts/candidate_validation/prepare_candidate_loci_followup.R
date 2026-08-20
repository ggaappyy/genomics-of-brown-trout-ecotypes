#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1L) normalizePath(args[[1]], mustWork = TRUE) else getwd()
flank <- if (length(args) >= 2L) as.integer(args[[2]]) else 50000L

result_dir <- file.path(base, "ecotype_snp_validation_corrected", "results")
followup_dir <- file.path(base, "ecotype_snp_validation_corrected", "followup_targets")
dir.create(followup_dir, recursive = TRUE, showWarnings = FALSE)

locus_file <- file.path(result_dir, "replicated_candidate_locus_summary.tsv")
strict_file <- file.path(result_dir, "stringent_143_replicated_candidate_snps.tsv")
qc_file <- file.path(result_dir, "baypass_9999_all_snps_qc80.tsv")
cluster_file <- file.path(base, "viz", "clusters_corrected", "baypass_clusters_9999.tsv")

loci <- fread(locus_file)
strict <- fread(strict_file)
qc <- fread(qc_file)
clusters <- fread(cluster_file)[, .(
  cluster_label,
  cluster_chr = chr,
  cluster_start = as.integer(start),
  cluster_end = as.integer(end),
  cluster_n_snps = as.integer(n_snps)
)]

# Exploratory priority definition: at least four stringent replicated SNPs.
priority <- loci[n_min_delta_025 >= 4L]
priority <- merge(priority, clusters, by = "cluster_label", all.x = TRUE)
priority[, `:=`(
  validation_start = pmax(1L, cluster_start - flank),
  validation_end = cluster_end + flank
)]
priority[, biomart_region := paste0(
  sub("^chr", "", cluster_chr), ":", validation_start, ":", validation_end
)]
setorder(priority, locus_priority_rank)

if (nrow(priority) != 6L) {
  warning("Pričakovanih je šest lokusov z >=4 strogimi SNP-ji; najdenih: ", nrow(priority))
}

priority_labels <- priority$cluster_label
priority_all_snps <- qc[cluster_label %in% priority_labels]
priority_strict_snps <- strict[cluster_label %in% priority_labels]

priority_bed <- priority[, .(
  chr = cluster_chr,
  start_0based = validation_start - 1L,
  end_1based_exclusive = validation_end,
  name = display_region
)]

strict_bed <- strict[, .(
  chr,
  start_0based = pos - 1L,
  end_1based_exclusive = pos,
  name = paste0(display_region, "|MRK", MRK)
)]

annotation_loci <- unique(strict[, .(cluster_label, display_region)])
annotation_loci <- merge(annotation_loci, clusters, by = "cluster_label", all.x = TRUE)
annotation_loci[, `:=`(
  annotation_start = pmax(1L, cluster_start - flank),
  annotation_end = cluster_end + flank
)]
annotation_loci[, biomart_region := paste0(
  sub("^chr", "", cluster_chr), ":", annotation_start, ":", annotation_end
)]
setorder(annotation_loci, cluster_chr, annotation_start)

fwrite(priority, file.path(followup_dir, "priority_6_multimarker_loci.tsv"), sep = "\t")
fwrite(priority_bed, file.path(followup_dir, "priority_6_multimarker_loci_50kb_flanks.bed"),
       sep = "\t", col.names = FALSE)
fwrite(priority[, .(biomart_region)],
       file.path(followup_dir, "priority_6_multimarker_loci_biomart_regions.txt"),
       sep = "\t", col.names = FALSE)
fwrite(priority_all_snps,
       file.path(followup_dir, "priority_6_loci_all_qc_baypass_snps.tsv"), sep = "\t")
fwrite(priority_strict_snps,
       file.path(followup_dir, "priority_6_loci_stringent_snps.tsv"), sep = "\t")
fwrite(strict_bed, file.path(followup_dir, "stringent_143_candidate_sites.bed"),
       sep = "\t", col.names = FALSE)
fwrite(annotation_loci,
       file.path(followup_dir, "all_stringent_candidate_loci_annotation_regions.tsv"), sep = "\t")
fwrite(annotation_loci[, .(biomart_region)],
       file.path(followup_dir, "all_stringent_candidate_loci_biomart_regions.txt"),
       sep = "\t", col.names = FALSE)

cat("[ŠEST PRIMARNIH VEČMARKERSKIH LOKUSOV]\n")
print(priority[, .(
  locus_priority_rank, display_region, cluster_chr, cluster_start, cluster_end,
  cluster_n_snps, n_qc_snps, n_same_direction_4of4, n_min_delta_025,
  maximum_min_abs_delta, validation_start, validation_end
)])
cat("\nŠtevilo strogih SNP-jev v teh lokusih:", nrow(priority_strict_snps), "\n")
cat("Število lokusov z vsaj enim od 143 strogih SNP-jev:", nrow(annotation_loci), "\n")
cat("[IZHOD]", followup_dir, "\n")
