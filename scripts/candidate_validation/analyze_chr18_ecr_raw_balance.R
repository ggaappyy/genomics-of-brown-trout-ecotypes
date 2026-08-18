#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1L) normalizePath(args[[1]], mustWork = TRUE) else getwd()
input_dir <- file.path(base, "ecotype_allele_validation_corrected", "bias_checks_chr18_ECR")
output_dir <- file.path(input_dir, "results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

counts_file <- file.path(input_dir, "chr18_ECR_65_sites_raw_allele_counts.tsv")
metadata_file <- file.path(input_dir, "sample_metadata.tsv")
candidates_file <- file.path(
  base, "ecotype_allele_validation_corrected", "results",
  "candidate_alleles_baypass_9999_same_direction_4of4.tsv"
)
depth_file <- file.path(input_dir, "chr18_ECR_depth_by_individual.tsv")
depth_bins_file <- file.path(input_dir, "chr18_ECR_depth_1kb_by_individual.tsv")

counts <- fread(counts_file, na.strings = c(".", ""))
metadata <- fread(metadata_file)
candidates <- fread(candidates_file)[region == "cl554"]
if (nrow(candidates) != 65L) stop("Pričakovanih je 65 kandidatnih markerjev")

counts <- merge(counts, metadata, by = "sample", all.x = TRUE)
if (anyNA(counts$population)) stop("Vzorcev ni mogoče povezati z metapodatki")

ad <- tstrsplit(counts$AD, ",", fixed = TRUE, fill = NA_character_)
counts[, `:=`(
  ref_count = suppressWarnings(as.numeric(ad[[1]])),
  alt_count = suppressWarnings(as.numeric(ad[[2]])),
  symbolic_count = if (length(ad) >= 3L) suppressWarnings(as.numeric(ad[[3]])) else 0
)]
counts[is.na(symbolic_count), symbolic_count := 0]
counts[, pileup_alt := sub(",<*>", "", alt, fixed = TRUE)]
counts[, informative_depth := ref_count + alt_count]
counts[, ref_fraction := fifelse(informative_depth > 0, ref_count / informative_depth, NA_real_)]

# Verify reference orientation against the candidate table. All sites are
# expected to have the lake-enriched minor allele, but this is tested rather
# than assumed.
orientation <- candidates[, .(
  position,
  major,
  minor,
  lake_enriched_allele,
  stream_enriched_allele
)]
observed_alleles <- unique(counts[, .(position, pileup_ref = ref, pileup_alt)])
orientation <- merge(orientation, observed_alleles, by = "position", all.x = TRUE)
orientation[, lake_enriched_is_reference := lake_enriched_allele == pileup_ref]
orientation[, lake_enriched_is_alt := lake_enriched_allele == pileup_alt]
if (any(!(orientation$lake_enriched_is_reference | orientation$lake_enriched_is_alt))) {
  stop("Jezerskega alela pri nekaterih markerjih ni med REF in prvim ALT alelom mpileupa")
}

counts <- merge(
  counts,
  orientation[, .(position, lake_enriched_allele, lake_enriched_is_reference)],
  by = "position", all.x = TRUE
)
counts[, `:=`(
  lake_allele_count = fifelse(lake_enriched_is_reference, ref_count, alt_count),
  stream_allele_count = fifelse(lake_enriched_is_reference, alt_count, ref_count)
)]

individual <- counts[informative_depth > 0, .(
  n_sites_with_reads = uniqueN(position),
  ref_reads = sum(ref_count, na.rm = TRUE),
  alt_reads = sum(alt_count, na.rm = TRUE),
  lake_allele_reads = sum(lake_allele_count, na.rm = TRUE),
  stream_allele_reads = sum(stream_allele_count, na.rm = TRUE),
  informative_reads = sum(informative_depth, na.rm = TRUE)
), by = .(sample, population, pair, ecotype)]
individual[, `:=`(
  ref_fraction = ref_reads / informative_reads,
  lake_allele_fraction = lake_allele_reads / informative_reads
)]
individual[, block_class := fifelse(
  lake_allele_fraction <= 0.20, "stream-associated-like",
  fifelse(lake_allele_fraction >= 0.80, "lake-associated-like", "intermediate")
)]
individual[, block_class := factor(
  block_class, levels = c("stream-associated-like", "intermediate", "lake-associated-like")
)]

depth <- fread(depth_file)
depth_wide <- dcast(
  depth,
  population + pair + ecotype + sample + bam ~ interval,
  value.var = c("mean_depth", "proportion_depth_0")
)
depth_wide[, flank_mean_depth :=
  (mean_depth_left_flank + mean_depth_right_flank) / 2]
depth_wide[, target_flank_ratio := mean_depth_chr18_ECR / flank_mean_depth]
depth_wide[, depth_qc_flag :=
  !is.finite(target_flank_ratio) |
  target_flank_ratio < 0.5 |
  target_flank_ratio > 2.0 |
  proportion_depth_0_chr18_ECR > 0.25]

individual <- merge(
  individual,
  depth_wide[, .(
    sample, target_flank_ratio, mean_depth_chr18_ECR,
    flank_mean_depth, proportion_depth_0_chr18_ECR, depth_qc_flag
  )],
  by = "sample", all.x = TRUE
)

depth_population <- depth_wide[, .(
  n_individuals = .N,
  mean_target_depth = mean(mean_depth_chr18_ECR, na.rm = TRUE),
  median_target_depth = median(mean_depth_chr18_ECR, na.rm = TRUE),
  mean_flank_depth = mean(flank_mean_depth, na.rm = TRUE),
  median_target_flank_ratio = median(target_flank_ratio, na.rm = TRUE),
  mean_target_zero_fraction = mean(proportion_depth_0_chr18_ECR, na.rm = TRUE),
  n_depth_qc_flags = sum(depth_qc_flag, na.rm = TRUE)
), by = .(pair, population, ecotype)]

depth_pair <- depth_wide[, {
  lake_values <- target_flank_ratio[ecotype == "lake"]
  stream_values <- target_flank_ratio[ecotype == "stream"]
  test <- wilcox.test(lake_values, stream_values, exact = FALSE)
  .(
    n_lake = length(lake_values),
    n_stream = length(stream_values),
    median_ratio_lake = median(lake_values, na.rm = TRUE),
    median_ratio_stream = median(stream_values, na.rm = TRUE),
    median_difference_lake_minus_stream =
      median(lake_values, na.rm = TRUE) - median(stream_values, na.rm = TRUE),
    wilcoxon_p = test$p.value
  )
}, by = pair]
depth_pair[, wilcoxon_q_bh := p.adjust(wilcoxon_p, method = "BH")]

depth_bins <- fread(depth_bins_file)
depth_bins[, bin_mid := (bin_start + bin_end) / 2]
depth_bins_population <- depth_bins[, .(
  n_individuals = uniqueN(sample),
  mean_depth = mean(mean_depth, na.rm = TRUE),
  mean_zero_fraction = mean(proportion_depth_0, na.rm = TRUE)
), by = .(population, pair, ecotype, chr, bin_start, bin_end, bin_mid)]

class_counts <- dcast(
  individual, pair + population + ecotype ~ block_class,
  fun.aggregate = length, value.var = "sample", fill = 0
)

frequency <- individual[, .(
  n_individuals = .N,
  lake_associated_like = sum(block_class == "lake-associated-like"),
  intermediate = sum(block_class == "intermediate"),
  stream_associated_like = sum(block_class == "stream-associated-like")
), by = .(pair, population, ecotype)]
frequency[, `:=`(
  lake_associated_haplotype_count = 2 * lake_associated_like + intermediate,
  total_haplotypes = 2 * n_individuals
)]
frequency[, lake_associated_haplotype_frequency := lake_associated_haplotype_count / total_haplotypes]

pair_frequency <- dcast(
  frequency, pair ~ ecotype,
  value.var = "lake_associated_haplotype_frequency"
)
pair_frequency[, delta_lake_minus_stream := lake - stream]

intermediate <- individual[block_class == "intermediate"]
set.seed(554)
bootstrap <- replicate(10000L, {
  ii <- sample.int(nrow(intermediate), nrow(intermediate), replace = TRUE)
  sum(intermediate$ref_reads[ii]) / sum(intermediate$informative_reads[ii])
})
balance <- data.table(
  n_individuals = nrow(intermediate),
  ref_reads = sum(intermediate$ref_reads),
  alt_reads = sum(intermediate$alt_reads),
  pooled_ref_fraction = sum(intermediate$ref_reads) / sum(intermediate$informative_reads),
  median_individual_ref_fraction = median(intermediate$ref_fraction),
  bootstrap_ci_low = unname(quantile(bootstrap, 0.025)),
  bootstrap_ci_high = unname(quantile(bootstrap, 0.975))
)
balance[, deviation_from_half := pooled_ref_fraction - 0.5]

fwrite(orientation, file.path(output_dir, "chr18_ECR_reference_orientation.tsv"), sep = "\t")
fwrite(individual, file.path(output_dir, "chr18_ECR_block_balance_by_individual.tsv"), sep = "\t")
fwrite(class_counts, file.path(output_dir, "chr18_ECR_block_classes_by_population.tsv"), sep = "\t")
fwrite(frequency, file.path(output_dir, "chr18_ECR_lake_block_frequency_by_population.tsv"), sep = "\t")
fwrite(pair_frequency, file.path(output_dir, "chr18_ECR_lake_block_frequency_pair_contrast.tsv"), sep = "\t")
fwrite(balance, file.path(output_dir, "chr18_ECR_intermediate_balance.tsv"), sep = "\t")
fwrite(depth_wide, file.path(output_dir, "chr18_ECR_depth_individual_normalized.tsv"), sep = "\t")
fwrite(depth_population, file.path(output_dir, "chr18_ECR_depth_population_summary.tsv"), sep = "\t")
fwrite(depth_pair, file.path(output_dir, "chr18_ECR_depth_ecotype_comparison.tsv"), sep = "\t")
fwrite(depth_bins_population, file.path(output_dir, "chr18_ECR_depth_1kb_population_summary.tsv"), sep = "\t")

cat("[REFERENCA] Jezerski alel je referenčni pri",
    sum(orientation$lake_enriched_is_reference), "od", nrow(orientation), "markerjev\n")
cat("[RAZREDI]\n")
print(class_counts)
cat("\n[FREKVENCE]\n")
print(pair_frequency)
cat("\n[VMESNI RAZRED: ALELNO RAVNOTEŽJE]\n")
print(balance)
cat("\n[GLOBINA]\n")
print(depth_population)
cat("\n[IZHOD]", output_dir, "\n")
