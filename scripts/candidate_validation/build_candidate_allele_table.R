#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1L) normalizePath(args[[1]], mustWork = TRUE) else getwd()

validation_dir <- if (length(args) >= 2L) {
  normalizePath(args[[2]], mustWork = TRUE)
} else {
  file.path(base, "ecotype_allele_validation")
}
clusters_dir <- if (length(args) >= 3L) {
  normalizePath(args[[3]], mustWork = TRUE)
} else {
  file.path(base, "viz", "clusters")
}
maf_dir <- file.path(validation_dir, "mafs")
fst_file <- file.path(validation_dir, "fst", "candidate_regions_site_fst.tsv")
regions_file <- file.path(clusters_dir, "baypass_hits_9999_clustered_strong_n50.tsv")
hits_file <- file.path(clusters_dir, "baypass_hits_9999_clustered.tsv")
out_dir <- file.path(validation_dir, "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

populations <- c(
  "bld_lac", "bld_riv", "boh_lac", "boh_riv",
  "swe_lac", "swe_riv", "swz_lac", "swz_riv"
)
pairs <- c("bld", "boh", "swe", "swz")
keys <- c("region", "chromo", "position", "major", "minor")

read_population <- function(population) {
  path <- file.path(maf_dir, paste0(population, ".candidate_regions.mafs.tsv"))
  if (!file.exists(path)) stop("Missing population MAF extract: ", path)
  x <- fread(path)
  required <- c("chromo", "position", "major", "minor", "knownEM", "nInd", "region")
  if (!all(required %in% names(x))) {
    stop(path, " is missing: ", paste(setdiff(required, names(x)), collapse = ", "))
  }
  x[, `:=`(
    chromo = as.character(chromo),
    position = as.integer(position),
    major = as.character(major),
    minor = as.character(minor),
    region = as.character(region),
    knownEM = as.numeric(knownEM),
    nInd = as.integer(nInd)
  )]
  if (anyDuplicated(x, by = keys)) stop("Duplicated allele key in ", path)
  setnames(x, c("knownEM", "nInd"), c(paste0("p_", population), paste0("n_", population)))
  x[, c(keys, paste0("p_", population), paste0("n_", population)), with = FALSE]
}

message("Reading eight population MAF extracts")
population_tables <- lapply(populations, read_population)
alleles <- Reduce(function(x, y) merge(x, y, by = keys, all = TRUE), population_tables)

p_columns <- paste0("p_", populations)
n_columns <- paste0("n_", populations)
alleles[, complete_maf_8pops := rowSums(!is.na(.SD)) == length(p_columns), .SDcols = p_columns]

# The maximum observed nInd in the extracted regions is treated as the nominal
# sample size for that population. The threshold is reported explicitly.
nominal_n <- setNames(
  vapply(populations, function(pop) max(alleles[[paste0("n_", pop)]], na.rm = TRUE), numeric(1)),
  populations
)
minimum_n80 <- ceiling(0.8 * nominal_n)
minimum_n90 <- ceiling(0.9 * nominal_n)

pass_n80 <- rep(TRUE, nrow(alleles))
pass_n90 <- rep(TRUE, nrow(alleles))
for (pop in populations) {
  values <- alleles[[paste0("n_", pop)]]
  pass_n80 <- pass_n80 & !is.na(values) & values >= minimum_n80[[pop]]
  pass_n90 <- pass_n90 & !is.na(values) & values >= minimum_n90[[pop]]
}
alleles[, `:=`(pass_nind80_8pops = pass_n80, pass_nind90_8pops = pass_n90)]

sample_thresholds <- data.table(
  population = populations,
  nominal_n = as.integer(nominal_n),
  minimum_n80 = as.integer(minimum_n80),
  minimum_n90 = as.integer(minimum_n90)
)
fwrite(sample_thresholds, file.path(out_dir, "population_nInd_thresholds.tsv"), sep = "\t")

for (pair in pairs) {
  alleles[, paste0("delta_", pair) :=
            get(paste0("p_", pair, "_lac")) - get(paste0("p_", pair, "_riv"))]
}

delta_columns <- paste0("delta_", pairs)
delta_matrix <- as.matrix(alleles[, ..delta_columns])
complete_delta <- rowSums(!is.na(delta_matrix)) == length(pairs)
n_lake_higher <- rowSums(delta_matrix > 0, na.rm = TRUE)
n_stream_higher <- rowSums(delta_matrix < 0, na.rm = TRUE)

alleles[, `:=`(
  n_pairs_lake_higher = n_lake_higher,
  n_pairs_stream_higher = n_stream_higher,
  same_direction_4of4 = complete_delta & (n_lake_higher == 4L | n_stream_higher == 4L),
  ecotype_with_higher_minor_allele = fifelse(
    complete_delta & n_lake_higher == 4L, "lake",
    fifelse(complete_delta & n_stream_higher == 4L, "stream", NA_character_)
  ),
  min_abs_delta = apply(abs(delta_matrix), 1L, function(x) if (anyNA(x)) NA_real_ else min(x)),
  mean_abs_delta = apply(abs(delta_matrix), 1L, function(x) if (anyNA(x)) NA_real_ else mean(x)),
  max_abs_delta = apply(abs(delta_matrix), 1L, function(x) if (anyNA(x)) NA_real_ else max(x))
)]

# Translate the technical major/minor coding into ecotype-oriented alleles.
# If the tracked minor allele is consistently higher in lakes, it is the
# lake-enriched allele; if it is consistently higher in streams, the major
# allele is lake-enriched (and vice versa for the stream-enriched allele).
alleles[, `:=`(
  lake_enriched_allele = fifelse(
    same_direction_4of4 & ecotype_with_higher_minor_allele == "lake", minor,
    fifelse(same_direction_4of4 & ecotype_with_higher_minor_allele == "stream", major, NA_character_)
  ),
  stream_enriched_allele = fifelse(
    same_direction_4of4 & ecotype_with_higher_minor_allele == "lake", major,
    fifelse(same_direction_4of4 & ecotype_with_higher_minor_allele == "stream", minor, NA_character_)
  )
)]

near_fixed <- matrix(FALSE, nrow = nrow(alleles), ncol = length(pairs))
enriched_80_20 <- matrix(FALSE, nrow = nrow(alleles), ncol = length(pairs))
for (j in seq_along(pairs)) {
  pair <- pairs[[j]]
  lake <- alleles[[paste0("p_", pair, "_lac")]]
  stream <- alleles[[paste0("p_", pair, "_riv")]]
  near_fixed[, j] <- (lake >= 0.9 & stream <= 0.1) | (stream >= 0.9 & lake <= 0.1)
  enriched_80_20[, j] <- (lake >= 0.8 & stream <= 0.2) | (stream >= 0.8 & lake <= 0.2)
}
alleles[, `:=`(
  n_pairs_near_fixed_90_10 = rowSums(near_fixed, na.rm = TRUE),
  n_pairs_enriched_80_20 = rowSums(enriched_80_20, na.rm = TRUE)
)]

message("Adding BayPass 99.99% hits")
regions <- fread(regions_file)[, .(region = as.character(cluster_label))]
hits <- fread(hits_file)
hits <- hits[cluster_label %in% regions$region, .(
  region = as.character(cluster_label),
  chromo = as.character(chr),
  position = as.integer(pos),
  MRK = as.integer(MRK),
  C2 = as.numeric(C2),
  baypass_9999 = TRUE
)]
if (anyDuplicated(hits, by = c("region", "chromo", "position"))) {
  stop("Duplicated BayPass coordinate within a candidate region")
}
alleles <- merge(alleles, hits, by = c("region", "chromo", "position"), all.x = TRUE)
alleles[is.na(baypass_9999), baypass_9999 := FALSE]

message("Adding site-wise FST")
fst <- fread(fst_file)
required_fst <- c("pair", "region", "chr", "pos", "A", "B", "fst")
if (!all(required_fst %in% names(fst))) stop("FST file has unexpected columns")
fst[, `:=`(
  pair = as.character(pair), region = as.character(region),
  chr = as.character(chr), pos = as.integer(pos),
  A = as.numeric(A), B = as.numeric(B), fst = as.numeric(fst)
)]

fst_wide <- dcast(
  fst,
  region + chr + pos ~ pair,
  value.var = c("A", "B", "fst")
)
setnames(fst_wide, c("chr", "pos"), c("chromo", "position"))
alleles <- merge(alleles, fst_wide, by = c("region", "chromo", "position"), all.x = TRUE)
fst_columns <- paste0("fst_", pairs)
alleles[, n_pairs_with_fst := rowSums(!is.na(.SD)), .SDcols = fst_columns]
alleles[, fst_available_4of4 := n_pairs_with_fst == 4L]

# Pair-specific regional FST uses every quality-controlled FST site available
# in that pair. Negative per-site estimates are retained in A before summing.
regional_fst_pair_specific <- fst[, .(
  n_sites = .N,
  sum_A = sum(A, na.rm = TRUE),
  sum_B = sum(B, na.rm = TRUE),
  weighted_fst = sum(A, na.rm = TRUE) / sum(B, na.rm = TRUE),
  median_site_fst = median(fst, na.rm = TRUE),
  q95_site_fst = quantile(fst, 0.95, na.rm = TRUE)
), by = .(region, pair)]

# Sensitivity analysis using only coordinates represented in all four pairs.
fst_wide[, common_fst_4pairs := rowSums(!is.na(.SD)) == 4L, .SDcols = fst_columns]
regional_fst_common <- rbindlist(lapply(pairs, function(pair) {
  fst_wide[common_fst_4pairs == TRUE, .(
    n_sites = .N,
    sum_A = sum(get(paste0("A_", pair)), na.rm = TRUE),
    sum_B = sum(get(paste0("B_", pair)), na.rm = TRUE),
    weighted_fst = sum(get(paste0("A_", pair)), na.rm = TRUE) /
      sum(get(paste0("B_", pair)), na.rm = TRUE)
  ), by = region][, pair := pair]
}), use.names = TRUE)

primary <- alleles[complete_maf_8pops == TRUE & pass_nind80_8pops == TRUE]
region_allele_summary <- primary[, .(
  n_common_qc_snps = .N,
  n_baypass_9999 = sum(baypass_9999),
  n_same_direction_4of4 = sum(same_direction_4of4),
  n_baypass_9999_same_direction_4of4 = sum(baypass_9999 & same_direction_4of4),
  proportion_same_direction_4of4 = mean(same_direction_4of4),
  proportion_baypass_same_direction_4of4 = fifelse(
    sum(baypass_9999) > 0L,
    sum(baypass_9999 & same_direction_4of4) / sum(baypass_9999),
    NA_real_
  ),
  n_same_direction_min_delta_025 = sum(same_direction_4of4 & min_abs_delta >= 0.25, na.rm = TRUE),
  n_baypass_same_direction_min_delta_025 = sum(
    baypass_9999 & same_direction_4of4 & min_abs_delta >= 0.25,
    na.rm = TRUE
  ),
  n_same_direction_min_delta_050 = sum(same_direction_4of4 & min_abs_delta >= 0.50, na.rm = TRUE),
  n_enriched_80_20_all4 = sum(same_direction_4of4 & n_pairs_enriched_80_20 == 4L),
  n_near_fixed_90_10_all4 = sum(same_direction_4of4 & n_pairs_near_fixed_90_10 == 4L),
  n_fst_available_4of4 = sum(fst_available_4of4)
), by = region]

setorder(alleles, region, chromo, position)
priority <- primary[same_direction_4of4 == TRUE]
setorder(priority, -baypass_9999, -min_abs_delta, -mean_abs_delta)
priority_baypass <- priority[baypass_9999 == TRUE]
near_fixed_all4 <- priority[n_pairs_near_fixed_90_10 == 4L]

fwrite(alleles, file.path(out_dir, "candidate_alleles_all_union.tsv"), sep = "\t")
fwrite(primary, file.path(out_dir, "candidate_alleles_common_qc80.tsv"), sep = "\t")
fwrite(priority, file.path(out_dir, "candidate_alleles_same_direction_4of4.tsv"), sep = "\t")
fwrite(priority_baypass, file.path(out_dir, "candidate_alleles_baypass_9999_same_direction_4of4.tsv"), sep = "\t")
fwrite(near_fixed_all4, file.path(out_dir, "candidate_alleles_near_fixed_90_10_all4.tsv"), sep = "\t")
fwrite(region_allele_summary, file.path(out_dir, "candidate_regions_allele_summary.tsv"), sep = "\t")
fwrite(regional_fst_pair_specific, file.path(out_dir, "candidate_regions_fst_pair_specific_sites.tsv"), sep = "\t")
fwrite(regional_fst_common, file.path(out_dir, "candidate_regions_fst_common_4pairs_sites.tsv"), sep = "\t")

message("Union allele coordinates: ", nrow(alleles))
message("Complete eight-population MAF coordinates: ", sum(alleles$complete_maf_8pops))
message("Primary common QC80 coordinates: ", nrow(primary))
message("Same-direction 4/4 alleles: ", nrow(priority))
message("BayPass 99.99% and same-direction 4/4 alleles: ", nrow(priority_baypass))
message("Near-fixed 90/10 in all four pairs: ", nrow(near_fixed_all4))
message("Results written to: ", out_dir)
