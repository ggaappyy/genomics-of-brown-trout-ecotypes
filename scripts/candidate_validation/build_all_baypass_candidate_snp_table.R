#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1L) normalizePath(args[[1]], mustWork = TRUE) else getwd()

root <- file.path(base, "ecotype_snp_validation_corrected")
maf_dir <- file.path(root, "mafs")
fst_file <- file.path(root, "fst", "baypass_9999_site_fst.tsv")
hits_file <- file.path(base, "viz", "clusters_corrected", "baypass_hits_9999_clustered.tsv")
clusters_file <- file.path(base, "viz", "clusters_corrected", "baypass_clusters_9999.tsv")
out_dir <- file.path(root, "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

populations <- c(
  "bld_lac", "bld_riv", "boh_lac", "boh_riv",
  "swe_lac", "swe_riv", "swz_lac", "swz_riv"
)
pairs <- c("bld", "boh", "swe", "swz")

hits <- fread(hits_file)[, .(
  MRK = as.integer(MRK),
  cluster_label = as.character(cluster_label),
  chr = as.character(chr),
  pos = as.integer(pos),
  C2 = as.numeric(C2),
  log10_inv_p = as.numeric(`log10(1/pval)`)
)]
if (nrow(hits) != 3923L || anyDuplicated(hits$MRK)) {
  stop("Pričakovana je enolična tabela 3923 BayPass zadetkov")
}

clusters <- fread(clusters_file)[, .(
  cluster_label = as.character(cluster_label),
  cluster_n_snps = as.integer(n_snps),
  cluster_start = as.integer(start),
  cluster_end = as.integer(end),
  cluster_width_bp = as.integer(width_bp),
  cluster_max_C2 = as.numeric(max_C2)
)]
hits <- merge(hits, clusters, by = "cluster_label", all.x = TRUE)
hits[, `:=`(
  in_49_regions_gt15 = cluster_n_snps > 15L,
  in_8_regions_ge50 = cluster_n_snps >= 50L,
  display_region = fifelse(cluster_label == "cl554", "chr18-ECR", cluster_label)
)]

read_maf <- function(pop) {
  f <- file.path(maf_dir, paste0(pop, ".baypass_9999.mafs.tsv"))
  if (!file.exists(f)) stop("Manjka: ", f)
  x <- fread(f)
  required <- c("chromo", "position", "major", "minor", "ref", "knownEM", "nInd", "MRK")
  if (!all(required %in% names(x))) stop("Nepričakovani stolpci v ", f)
  x <- x[, .(
    MRK = as.integer(MRK),
    maf_chr = as.character(chromo),
    maf_pos = as.integer(position),
    major = as.character(major),
    minor = as.character(minor),
    ref = as.character(ref),
    frequency = as.numeric(knownEM),
    nInd = as.integer(nInd)
  )]
  if (anyDuplicated(x$MRK)) stop("Podvojen MRK v ", f)
  setnames(
    x,
    c("maf_chr", "maf_pos", "major", "minor", "ref", "frequency", "nInd"),
    paste0(c("maf_chr_", "maf_pos_", "major_", "minor_", "ref_", "p_", "n_"), pop)
  )
  x
}

message("Branje osmih populacijskih MAF tabel")
maf_tables <- lapply(populations, read_maf)
snps <- Reduce(function(a, b) merge(a, b, by = "MRK", all = TRUE), maf_tables)
snps <- merge(hits, snps, by = "MRK", all.x = TRUE)

# Coordinate and allele coding audit across all populations.
for (pop in populations) {
  chr_col <- paste0("maf_chr_", pop)
  pos_col <- paste0("maf_pos_", pop)
  snps[, paste0("coordinate_match_", pop) :=
         !is.na(get(chr_col)) & get(chr_col) == chr & get(pos_col) == pos]
}
coord_cols <- paste0("coordinate_match_", populations)
snps[, n_populations_coordinate_match := rowSums(.SD, na.rm = TRUE), .SDcols = coord_cols]

major_cols <- paste0("major_", populations)
minor_cols <- paste0("minor_", populations)
ref_cols <- paste0("ref_", populations)
snps[, allele_coding_consistent := apply(.SD, 1L, function(z) {
  major <- z[seq_along(populations)]
  minor <- z[length(populations) + seq_along(populations)]
  ref <- z[2L * length(populations) + seq_along(populations)]
  length(unique(na.omit(major))) <= 1L &&
    length(unique(na.omit(minor))) <= 1L &&
    length(unique(na.omit(ref))) <= 1L
}), .SDcols = c(major_cols, minor_cols, ref_cols)]

snps[, `:=`(
  major = get(major_cols[1]),
  minor = get(minor_cols[1]),
  ref = get(ref_cols[1])
)]

p_cols <- paste0("p_", populations)
n_cols <- paste0("n_", populations)
snps[, complete_frequency_8pops := rowSums(!is.na(.SD)) == 8L, .SDcols = p_cols]

nominal_n <- setNames(
  vapply(populations, function(pop) max(snps[[paste0("n_", pop)]], na.rm = TRUE), numeric(1)),
  populations
)
min_n80 <- ceiling(0.8 * nominal_n)
pass80 <- rep(TRUE, nrow(snps))
for (pop in populations) {
  x <- snps[[paste0("n_", pop)]]
  pass80 <- pass80 & !is.na(x) & x >= min_n80[[pop]]
}
snps[, pass_nind80_8pops := pass80]

for (pair in pairs) {
  snps[, paste0("delta_", pair) :=
         get(paste0("p_", pair, "_lac")) - get(paste0("p_", pair, "_riv"))]
}
delta_cols <- paste0("delta_", pairs)
delta_matrix <- as.matrix(snps[, ..delta_cols])
complete_delta <- rowSums(!is.na(delta_matrix)) == 4L
snps[, `:=`(
  n_pairs_lake_minor_higher = rowSums(delta_matrix > 0, na.rm = TRUE),
  n_pairs_stream_minor_higher = rowSums(delta_matrix < 0, na.rm = TRUE),
  same_direction_4of4 = complete_delta &
    (rowSums(delta_matrix > 0, na.rm = TRUE) == 4L |
       rowSums(delta_matrix < 0, na.rm = TRUE) == 4L),
  min_abs_delta = apply(abs(delta_matrix), 1L, function(z) if (anyNA(z)) NA_real_ else min(z)),
  mean_abs_delta = apply(abs(delta_matrix), 1L, function(z) if (anyNA(z)) NA_real_ else mean(z)),
  median_abs_delta = apply(abs(delta_matrix), 1L, function(z) if (anyNA(z)) NA_real_ else median(z)),
  max_abs_delta = apply(abs(delta_matrix), 1L, function(z) if (anyNA(z)) NA_real_ else max(z))
)]
snps[, direction := fifelse(
  same_direction_4of4 & n_pairs_lake_minor_higher == 4L, "minor_higher_in_lake",
  fifelse(same_direction_4of4 & n_pairs_stream_minor_higher == 4L,
          "minor_higher_in_stream", "not_concordant_4of4")
)]
snps[, `:=`(
  lake_enriched_allele = fifelse(
    direction == "minor_higher_in_lake", minor,
    fifelse(direction == "minor_higher_in_stream", major, NA_character_)
  ),
  stream_enriched_allele = fifelse(
    direction == "minor_higher_in_lake", major,
    fifelse(direction == "minor_higher_in_stream", minor, NA_character_)
  )
)]
snps[, lake_enriched_is_reference := lake_enriched_allele == ref]

message("Dodajanje site-wise FST")
fst <- fread(fst_file)
fst[, `:=`(
  pair = as.character(pair), MRK = as.integer(MRK),
  chr = as.character(chr), pos = as.integer(pos), fst = as.numeric(fst)
)]
if (anyDuplicated(fst, by = c("MRK", "pair"))) stop("Podvojen MRK/pair v FST tabeli")
fst_wide <- dcast(fst, MRK ~ pair, value.var = "fst")
for (pair in pairs) {
  if (!(pair %in% names(fst_wide))) fst_wide[, (pair) := NA_real_]
}
setnames(fst_wide, pairs, paste0("fst_", pairs))
snps <- merge(snps, fst_wide, by = "MRK", all.x = TRUE)
fst_cols <- paste0("fst_", pairs)
snps[, n_pairs_fst_available := rowSums(!is.na(.SD)), .SDcols = fst_cols]
snps[, min_fst_4pairs := apply(.SD, 1L, function(z) {
  if (anyNA(z)) NA_real_ else min(z)
}), .SDcols = fst_cols]
snps[, mean_fst_available := rowMeans(.SD, na.rm = TRUE), .SDcols = fst_cols]
snps[!is.finite(mean_fst_available), mean_fst_available := NA_real_]

primary <- snps[
  complete_frequency_8pops == TRUE & pass_nind80_8pops == TRUE &
    allele_coding_consistent == TRUE & n_populations_coordinate_match == 8L
]

strata <- list(
  all_3923 = primary,
  regions_49_gt15 = primary[in_49_regions_gt15 == TRUE],
  regions_8_ge50 = primary[in_8_regions_ge50 == TRUE]
)
summary <- rbindlist(lapply(names(strata), function(label) {
  x <- strata[[label]]
  data.table(
    stratum = label,
    n_qc_snps = nrow(x),
    n_same_direction_4of4 = sum(x$same_direction_4of4, na.rm = TRUE),
    proportion_same_direction_4of4 = mean(x$same_direction_4of4, na.rm = TRUE),
    n_same_direction_min_delta_010 = sum(x$same_direction_4of4 & x$min_abs_delta >= 0.10, na.rm = TRUE),
    n_same_direction_min_delta_025 = sum(x$same_direction_4of4 & x$min_abs_delta >= 0.25, na.rm = TRUE),
    n_same_direction_min_delta_050 = sum(x$same_direction_4of4 & x$min_abs_delta >= 0.50, na.rm = TRUE),
    n_fst_available_4of4 = sum(x$n_pairs_fst_available == 4L),
    median_min_abs_delta_concordant = median(x$min_abs_delta[x$same_direction_4of4], na.rm = TRUE)
  )
}), use.names = TRUE)

ranked <- primary[same_direction_4of4 == TRUE]
setorder(ranked, -min_abs_delta, -mean_abs_delta, -C2)
ranked[, replication_rank := .I]

fwrite(
  data.table(
    population = populations,
    nominal_n = as.integer(nominal_n),
    minimum_n80 = as.integer(min_n80)
  ),
  file.path(out_dir, "population_nInd_thresholds.tsv"), sep = "\t"
)
fwrite(snps, file.path(out_dir, "baypass_9999_all_snps_full.tsv"), sep = "\t")
fwrite(primary, file.path(out_dir, "baypass_9999_all_snps_qc80.tsv"), sep = "\t")
fwrite(ranked, file.path(out_dir, "baypass_9999_same_direction_4of4_ranked.tsv"), sep = "\t")
fwrite(summary, file.path(out_dir, "baypass_9999_replication_summary_by_stratum.tsv"), sep = "\t")
top200 <- ranked[seq_len(min(nrow(ranked), 200L))]
fwrite(
  top200,
  file.path(out_dir, "baypass_9999_top200_replicated_snps.tsv"), sep = "\t"
)

cat("[QC]\n")
cat("BayPass zadetki:", nrow(snps), "\n")
cat("Popoln QC80 nabor:", nrow(primary), "\n")
cat("Neskladno alelno kodiranje:", sum(!snps$allele_coding_consistent), "\n")
cat("\n[POVZETEK]\n")
print(summary)
cat("\n[TOP 20 PONOVLJIVIH SNP-JEV]\n")
top20 <- ranked[seq_len(min(nrow(ranked), 20L))]
print(top20[, .(
  replication_rank, MRK, chr, pos, display_region, cluster_n_snps, C2,
  direction, min_abs_delta, mean_abs_delta,
  delta_bld, delta_boh, delta_swe, delta_swz,
  fst_bld, fst_boh, fst_swe, fst_swz
)])
cat("\n[IZHOD]", out_dir, "\n")
