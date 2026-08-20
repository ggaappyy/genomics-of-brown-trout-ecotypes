#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1L) normalizePath(args[[1]], mustWork = TRUE) else getwd()
root <- file.path(base, "ecotype_snp_validation_corrected", "results")
qc_file <- file.path(root, "baypass_9999_all_snps_qc80.tsv")
ranked_file <- file.path(root, "baypass_9999_same_direction_4of4_ranked.tsv")

qc <- fread(qc_file)
ranked <- fread(ranked_file)

if (nrow(qc) != 3624L) {
  warning("QC80 nabor nima pričakovanih 3624 vrstic: ", nrow(qc))
}

rank_lookup <- ranked[, .(MRK, replication_rank)]
qc <- merge(qc, rank_lookup, by = "MRK", all.x = TRUE)

loci <- qc[, .(
  chr = first(chr),
  start = min(pos),
  end = max(pos),
  cluster_n_snps_original = first(cluster_n_snps),
  n_qc_snps = .N,
  n_same_direction_4of4 = sum(same_direction_4of4, na.rm = TRUE),
  proportion_same_direction_4of4 = mean(same_direction_4of4, na.rm = TRUE),
  n_min_delta_010 = sum(same_direction_4of4 & min_abs_delta >= 0.10, na.rm = TRUE),
  n_min_delta_025 = sum(same_direction_4of4 & min_abs_delta >= 0.25, na.rm = TRUE),
  proportion_min_delta_025 = mean(same_direction_4of4 & min_abs_delta >= 0.25, na.rm = TRUE),
  maximum_min_abs_delta = {
    z <- min_abs_delta[same_direction_4of4 & !is.na(min_abs_delta)]
    if (length(z)) max(z) else NA_real_
  },
  median_min_abs_delta = {
    z <- min_abs_delta[same_direction_4of4 & !is.na(min_abs_delta)]
    if (length(z)) median(z) else NA_real_
  },
  maximum_C2 = max(C2, na.rm = TRUE),
  best_replication_rank = {
    z <- replication_rank[!is.na(replication_rank)]
    if (length(z)) as.integer(min(z)) else NA_integer_
  },
  n_fst_available_4of4 = sum(n_pairs_fst_available == 4L, na.rm = TRUE),
  in_49_regions_gt15 = first(in_49_regions_gt15),
  in_8_regions_ge50 = first(in_8_regions_ge50)
), by = .(cluster_label, display_region)]

setorder(
  loci,
  -n_min_delta_025,
  -maximum_min_abs_delta,
  -n_same_direction_4of4,
  -maximum_C2
)
loci[, locus_priority_rank := .I]

stringent <- qc[
  same_direction_4of4 == TRUE & !is.na(min_abs_delta) & min_abs_delta >= 0.25
]
setorder(stringent, -min_abs_delta, -mean_abs_delta, -C2)
stringent[, stringent_rank := .I]

outside49 <- stringent[in_49_regions_gt15 == FALSE]
outside8 <- stringent[in_8_regions_ge50 == FALSE]

fwrite(loci, file.path(root, "replicated_candidate_locus_summary.tsv"), sep = "\t")
fwrite(stringent, file.path(root, "stringent_143_replicated_candidate_snps.tsv"), sep = "\t")
fwrite(outside49, file.path(root, "stringent_replicated_snps_outside_49_regions.tsv"), sep = "\t")
fwrite(outside8, file.path(root, "stringent_replicated_snps_outside_8_regions.tsv"), sep = "\t")

cat("[STROGI DELOVNI NABOR]\n")
cat("SNP-ji s skladno smerjo 4/4 in min |delta p| >= 0,25:", nrow(stringent), "\n")
cat("V 49 regijah:", sum(stringent$in_49_regions_gt15), "\n")
cat("V 8 regijah:", sum(stringent$in_8_regions_ge50), "\n")
cat("Zunaj 49 regij:", nrow(outside49), "\n\n")

cat("[NAJMOČNEJŠI LOKUSI]\n")
print(loci[seq_len(min(nrow(loci), 20L)), .(
  locus_priority_rank, display_region, chr, start, end,
  cluster_n_snps_original, n_qc_snps, n_same_direction_4of4,
  n_min_delta_025, proportion_min_delta_025,
  maximum_min_abs_delta, best_replication_rank,
  in_49_regions_gt15, in_8_regions_ge50
)])

cat("\n[STROGI KANDIDATI ZUNAJ 49 REGIJ]\n")
print(outside49[seq_len(min(nrow(outside49), 30L)), .(
  stringent_rank, MRK, chr, pos, display_region, cluster_n_snps,
  C2, min_abs_delta, mean_abs_delta,
  delta_bld, delta_boh, delta_swe, delta_swz,
  fst_bld, fst_boh, fst_swe, fst_swz
)])

cat("\n[IZHOD]", root, "\n")
