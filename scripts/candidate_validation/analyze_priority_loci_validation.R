#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1L) normalizePath(args[[1]], mustWork = TRUE) else getwd()
input_dir <- file.path(base, "ecotype_snp_validation_corrected", "priority_loci_validation")
output_dir <- file.path(input_dir, "results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

depth_file <- file.path(input_dir, "priority_5_depth_by_individual.tsv")
snp_depth_file <- file.path(input_dir, "priority_5_candidate_snp_depth.tsv")
counts_file <- file.path(input_dir, "priority_5_sites_raw_allele_counts.tsv")
metadata_file <- file.path(input_dir, "sample_metadata.tsv")
candidates_file <- file.path(input_dir, "priority_5_same_direction_candidate_snps.tsv")

for (file in c(depth_file, snp_depth_file, counts_file, metadata_file, candidates_file)) {
  if (!file.exists(file)) stop("Manjka: ", file)
}

depth <- fread(depth_file)
snp_depth <- fread(snp_depth_file)
counts <- fread(counts_file, na.strings = c(".", ""))
metadata <- fread(metadata_file)
candidates <- fread(candidates_file)

if (nrow(candidates) != 56L || uniqueN(candidates$locus) != 5L) {
  stop("Pričakovanih je 56 skladnih SNP-jev v petih novih lokusih")
}
if (uniqueN(metadata$sample) != 112L) stop("Pričakovanih je 112 enoličnih vzorcev")
if (nrow(snp_depth) != 56L * 112L ||
    uniqueN(snp_depth[, .(chr, position)]) != 56L) {
  stop("Tabela globine nima vseh 56 mest pri 112 osebkih")
}

depth[, `:=`(
  mean_depth = as.numeric(mean_depth),
  proportion_depth_0 = as.numeric(proportion_depth_0),
  proportion_depth_ge1 = as.numeric(proportion_depth_ge1),
  proportion_depth_ge3 = as.numeric(proportion_depth_ge3),
  max_depth = as.numeric(max_depth)
)]
snp_depth[, `:=`(position = as.integer(position), depth = as.numeric(depth))]

wide <- dcast(
  depth,
  locus + display_region + population + pair + ecotype + sample + bam ~ interval,
  value.var = c(
    "mean_depth", "proportion_depth_0", "proportion_depth_ge1",
    "proportion_depth_ge3", "max_depth"
  )
)
wide[, flank_mean_depth := (mean_depth_left_flank + mean_depth_right_flank) / 2]
wide[, target_flank_ratio := mean_depth_target / flank_mean_depth]
wide[, log2_target_flank_ratio := log2(target_flank_ratio)]
wide[, flank_zero_fraction :=
       (proportion_depth_0_left_flank + proportion_depth_0_right_flank) / 2]
wide[, target_minus_flank_zero_fraction :=
       proportion_depth_0_target - flank_zero_fraction]
wide[, depth_qc_flag :=
       !is.finite(target_flank_ratio) |
       target_flank_ratio < 0.5 |
       target_flank_ratio > 2.0 |
       proportion_depth_0_target > 0.25]

population_depth <- wide[, .(
  n_individuals = .N,
  mean_target_depth = mean(mean_depth_target, na.rm = TRUE),
  median_target_depth = median(mean_depth_target, na.rm = TRUE),
  mean_flank_depth = mean(flank_mean_depth, na.rm = TRUE),
  mean_target_flank_ratio = mean(target_flank_ratio, na.rm = TRUE),
  median_target_flank_ratio = median(target_flank_ratio, na.rm = TRUE),
  min_target_flank_ratio = min(target_flank_ratio, na.rm = TRUE),
  max_target_flank_ratio = max(target_flank_ratio, na.rm = TRUE),
  mean_target_zero_fraction = mean(proportion_depth_0_target, na.rm = TRUE),
  n_depth_qc_flags = sum(depth_qc_flag, na.rm = TRUE)
), by = .(locus, display_region, pair, population, ecotype)]

pair_depth <- wide[, {
  lake <- target_flank_ratio[ecotype == "lake"]
  stream <- target_flank_ratio[ecotype == "stream"]
  test <- if (length(lake) && length(stream)) {
    suppressWarnings(wilcox.test(lake, stream, exact = FALSE))
  } else NULL
  .(
    n_lake = length(lake), n_stream = length(stream),
    median_ratio_lake = median(lake, na.rm = TRUE),
    median_ratio_stream = median(stream, na.rm = TRUE),
    median_difference_lake_minus_stream =
      median(lake, na.rm = TRUE) - median(stream, na.rm = TRUE),
    wilcoxon_p = if (is.null(test)) NA_real_ else test$p.value
  )
}, by = .(locus, display_region, pair)]
pair_depth[, wilcoxon_q_bh := p.adjust(wilcoxon_p, method = "BH")]

snp_depth <- merge(
  snp_depth,
  wide[, .(locus, population, pair, ecotype, sample,
           flank_mean_depth, mean_depth_target)],
  by = c("locus", "population", "pair", "ecotype", "sample"), all.x = TRUE
)
snp_depth[, `:=`(
  depth_over_individual_flank = depth / flank_mean_depth,
  depth_over_individual_region = depth / mean_depth_target
)]
snp_depth_summary <- snp_depth[, .(
  n_individuals = .N,
  mean_depth = mean(depth, na.rm = TRUE),
  median_depth = median(depth, na.rm = TRUE),
  proportion_depth_0 = mean(depth == 0, na.rm = TRUE),
  proportion_depth_ge3 = mean(depth >= 3, na.rm = TRUE),
  mean_depth_over_flank = mean(depth_over_individual_flank, na.rm = TRUE),
  median_depth_over_flank = median(depth_over_individual_flank, na.rm = TRUE),
  mean_depth_over_region = mean(depth_over_individual_region, na.rm = TRUE),
  maximum_depth = max(depth, na.rm = TRUE)
), by = .(locus, display_region, chr, position)]
snp_depth_summary[, candidate_depth_qc_flag :=
  mean_depth_over_flank < 0.5 |
  mean_depth_over_flank > 2.0 |
  proportion_depth_0 > 0.25]

# Parse arbitrary REF/ALT order and retrieve counts for the biologically
# oriented lake- and stream-enriched alleles.
counts[, `:=`(position = as.integer(position), DP = as.numeric(DP))]
counts <- merge(counts, metadata, by = "sample", all.x = TRUE)
if (anyNA(counts$population)) stop("Raw counts cannot be joined to sample metadata")
if (nrow(counts) != 56L * 112L || uniqueN(counts$sample) != 112L) {
  stop("Raw mpileup tabela nima vseh 56 mest pri 112 osebkih")
}
counts <- merge(
  counts,
  candidates[, .(
    locus, display_region, chr, position, MRK, reference,
    lake_enriched_allele, stream_enriched_allele, min_abs_delta, C2
  )],
  by = c("chr", "position"), all.x = TRUE
)
if (anyNA(counts$locus)) stop("Some raw-count coordinates are not candidate sites")

parse_one <- function(ref, alt, ad, lake, stream) {
  alt_vec <- if (is.na(alt) || alt == ".") character() else strsplit(alt, ",", fixed = TRUE)[[1]]
  alleles <- c(ref, alt_vec)
  values <- if (is.na(ad) || ad == ".") numeric() else suppressWarnings(as.numeric(strsplit(ad, ",", fixed = TRUE)[[1]]))
  values[is.na(values)] <- 0
  if (length(values) < length(alleles)) values <- c(values, rep(0, length(alleles) - length(values)))
  lake_i <- match(lake, alleles)
  stream_i <- match(stream, alleles)
  lake_count <- if (is.na(lake_i)) 0 else values[lake_i]
  stream_count <- if (is.na(stream_i)) 0 else values[stream_i]
  ref_is_candidate <- ref %in% c(lake, stream)
  ref_count <- if (length(values)) values[1] else 0
  candidate_nonref_count <- if (ref == lake) stream_count else if (ref == stream) lake_count else NA_real_
  list(
    lake_allele_count = lake_count,
    stream_allele_count = stream_count,
    candidate_ref_count = if (ref_is_candidate) ref_count else NA_real_,
    candidate_nonref_count = candidate_nonref_count,
    lake_allele_observed = !is.na(lake_i),
    stream_allele_observed = !is.na(stream_i),
    reference_is_candidate = ref_is_candidate
  )
}

parsed <- rbindlist(Map(
  parse_one, counts$ref, counts$alt, counts$AD,
  counts$lake_enriched_allele, counts$stream_enriched_allele
))
for (column in names(parsed)) counts[, (column) := parsed[[column]]]
counts[, informative_depth := lake_allele_count + stream_allele_count]
counts[, lake_allele_fraction := fifelse(
  informative_depth > 0, lake_allele_count / informative_depth, NA_real_
)]

orientation <- unique(counts[, .(
  locus, display_region, chr, position, reference, pileup_ref = ref, pileup_alt = alt,
  lake_enriched_allele, stream_enriched_allele,
  reference_matches_pileup = reference == ref,
  lake_is_reference = lake_enriched_allele == ref,
  stream_is_reference = stream_enriched_allele == ref,
  lake_allele_observed, stream_allele_observed, reference_is_candidate
)])
if (nrow(orientation) != 56L) stop("Raw mpileup ne vsebuje vseh 56 kandidatnih mest")
if (any(!orientation$reference_matches_pileup)) {
  stop("Referenčni alel iz MAF se na nekaterih mestih ne ujema z uporabljeno FASTA")
}
if (any(!orientation$reference_is_candidate)) {
  stop("At some sites neither ecotype-oriented candidate allele matches the reference")
}

n_candidates <- candidates[, .(n_candidate_sites = .N), by = locus]
individual <- counts[, .(
  n_sites_with_reads = uniqueN(position[informative_depth > 0]),
  lake_allele_reads = sum(lake_allele_count, na.rm = TRUE),
  stream_allele_reads = sum(stream_allele_count, na.rm = TRUE),
  candidate_ref_reads = sum(candidate_ref_count, na.rm = TRUE),
  candidate_nonref_reads = sum(candidate_nonref_count, na.rm = TRUE),
  informative_reads = sum(informative_depth, na.rm = TRUE)
), by = .(locus, display_region, sample, population, pair, ecotype)]
individual <- merge(individual, n_candidates, by = "locus", all.x = TRUE)
individual[, `:=`(
  lake_allele_fraction = lake_allele_reads / informative_reads,
  ref_fraction = candidate_ref_reads / (candidate_ref_reads + candidate_nonref_reads),
  score_qc = informative_reads >= 10 &
    n_sites_with_reads >= ceiling(0.5 * n_candidate_sites)
)]
individual[, score_class := fifelse(
  !score_qc, "insufficient-data",
  fifelse(lake_allele_fraction <= 0.20, "stream-associated-like",
          fifelse(lake_allele_fraction >= 0.80, "lake-associated-like", "intermediate"))
)]
individual[, score_class := factor(
  score_class,
  levels = c("stream-associated-like", "intermediate", "lake-associated-like", "insufficient-data")
)]
individual <- merge(
  individual,
  wide[, .(locus, sample, target_flank_ratio, mean_depth_target,
           flank_mean_depth, depth_qc_flag)],
  by = c("locus", "sample"), all.x = TRUE
)

class_counts <- dcast(
  individual,
  locus + display_region + pair + population + ecotype ~ score_class,
  fun.aggregate = length, value.var = "sample", fill = 0
)

frequency <- individual[score_qc == TRUE, .(
  n_scored_individuals = .N,
  lake_associated_like = sum(score_class == "lake-associated-like"),
  intermediate = sum(score_class == "intermediate"),
  stream_associated_like = sum(score_class == "stream-associated-like")
), by = .(locus, display_region, pair, population, ecotype)]
frequency[, `:=`(
  lake_associated_score_count = 2 * lake_associated_like + intermediate,
  total_scores = 2 * n_scored_individuals
)]
frequency[, lake_associated_score_frequency := lake_associated_score_count / total_scores]
pair_frequency <- dcast(
  frequency, locus + display_region + pair ~ ecotype,
  value.var = "lake_associated_score_frequency"
)
pair_frequency[, delta_lake_minus_stream := lake - stream]

balance_one <- function(x) {
  z <- x[score_qc == TRUE & score_class == "intermediate"]
  if (!nrow(z)) return(data.table(
    n_individuals = 0L, ref_reads = 0, nonref_reads = 0,
    pooled_ref_fraction = NA_real_, median_individual_ref_fraction = NA_real_,
    bootstrap_ci_low = NA_real_, bootstrap_ci_high = NA_real_, deviation_from_half = NA_real_
  ))
  pooled <- sum(z$candidate_ref_reads) /
    sum(z$candidate_ref_reads + z$candidate_nonref_reads)
  ci <- c(NA_real_, NA_real_)
  if (nrow(z) >= 2L) {
    boot <- replicate(10000L, {
      ii <- sample.int(nrow(z), nrow(z), replace = TRUE)
      sum(z$candidate_ref_reads[ii]) /
        sum(z$candidate_ref_reads[ii] + z$candidate_nonref_reads[ii])
    })
    ci <- unname(quantile(boot, c(0.025, 0.975), na.rm = TRUE))
  }
  data.table(
    n_individuals = nrow(z),
    ref_reads = sum(z$candidate_ref_reads),
    nonref_reads = sum(z$candidate_nonref_reads),
    pooled_ref_fraction = pooled,
    median_individual_ref_fraction = median(z$ref_fraction, na.rm = TRUE),
    bootstrap_ci_low = ci[1], bootstrap_ci_high = ci[2],
    deviation_from_half = pooled - 0.5
  )
}
set.seed(20260818)
balance <- rbindlist(lapply(split(individual, individual$locus), function(z) {
  cbind(z[1, .(locus, display_region)], balance_one(z))
}), use.names = TRUE)

site_population <- counts[, .(
  lake_allele_reads = sum(lake_allele_count, na.rm = TRUE),
  stream_allele_reads = sum(stream_allele_count, na.rm = TRUE),
  informative_reads = sum(informative_depth, na.rm = TRUE)
), by = .(locus, display_region, chr, position, pair, population, ecotype)]
site_population[, lake_allele_frequency_raw :=
  lake_allele_reads / informative_reads]

fwrite(wide, file.path(output_dir, "priority_loci_depth_individual_normalized.tsv"), sep = "\t")
fwrite(population_depth, file.path(output_dir, "priority_loci_depth_population_summary.tsv"), sep = "\t")
fwrite(pair_depth, file.path(output_dir, "priority_loci_depth_ecotype_comparison.tsv"), sep = "\t")
fwrite(snp_depth_summary, file.path(output_dir, "priority_loci_candidate_snp_depth_summary.tsv"), sep = "\t")
fwrite(orientation, file.path(output_dir, "priority_loci_reference_orientation.tsv"), sep = "\t")
fwrite(counts, file.path(output_dir, "priority_loci_raw_counts_oriented.tsv"), sep = "\t")
fwrite(individual, file.path(output_dir, "priority_loci_allele_score_by_individual.tsv"), sep = "\t")
fwrite(class_counts, file.path(output_dir, "priority_loci_score_classes_by_population.tsv"), sep = "\t")
fwrite(frequency, file.path(output_dir, "priority_loci_score_frequency_by_population.tsv"), sep = "\t")
fwrite(pair_frequency, file.path(output_dir, "priority_loci_score_frequency_pair_contrast.tsv"), sep = "\t")
fwrite(balance, file.path(output_dir, "priority_loci_intermediate_reference_balance.tsv"), sep = "\t")
fwrite(site_population, file.path(output_dir, "priority_loci_site_raw_frequency_by_population.tsv"), sep = "\t")

pair_labels <- c(bld = "Bled", boh = "Bohinj", swe = "Švedska", swz = "Švica")
wide[, pair_label := factor(pair_labels[pair], levels = pair_labels)]
wide[, ecotype_label := factor(ecotype, levels = c("lake", "stream"), labels = c("jezerka", "potočnica"))]
individual[, pair_label := factor(pair_labels[pair], levels = pair_labels)]
individual[, ecotype_label := factor(ecotype, levels = c("lake", "stream"), labels = c("jezerka", "potočnica"))]
colours <- c("jezerka" = "#08306B", "potočnica" = "#FF6F61")

p_depth <- ggplot(wide, aes(ecotype_label, target_flank_ratio, colour = ecotype_label)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey45") +
  geom_boxplot(outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.12, alpha = 0.7, size = 1.2) +
  facet_grid(display_region ~ pair_label, scales = "free_y") +
  scale_colour_manual(values = colours, guide = "none") +
  labs(x = NULL, y = "Globina v lokusu / povprečna globina v bokih") +
  theme_bw(base_size = 10)

p_score <- ggplot(
  individual[score_qc == TRUE],
  aes(ecotype_label, lake_allele_fraction, colour = ecotype_label)
) +
  geom_hline(yintercept = c(0.2, 0.8), linetype = "dotted", colour = "grey50") +
  geom_jitter(width = 0.12, alpha = 0.75, size = 1.3) +
  facet_grid(display_region ~ pair_label) +
  scale_colour_manual(values = colours, guide = "none") +
  labs(x = NULL, y = "Delež odčitkov jezersko obogatenega alela") +
  theme_bw(base_size = 10)

ggsave(file.path(output_dir, "priority_loci_normalized_depth.png"), p_depth,
       width = 12, height = 13, dpi = 320)
ggsave(file.path(output_dir, "priority_loci_normalized_depth.pdf"), p_depth,
       width = 12, height = 13)
ggsave(file.path(output_dir, "priority_loci_allele_score.png"), p_score,
       width = 12, height = 13, dpi = 320)
ggsave(file.path(output_dir, "priority_loci_allele_score.pdf"), p_score,
       width = 12, height = 13)

cat("[GLOBINA]\n")
cat("Osebki/lokusi z regionalnim depth-QC opozorilom:", sum(wide$depth_qc_flag, na.rm = TRUE), "od", nrow(wide), "\n")
cat("Kandidatni SNP-ji z depth-QC opozorilom:", sum(snp_depth_summary$candidate_depth_qc_flag, na.rm = TRUE), "od", nrow(snp_depth_summary), "\n\n")
cat("[REFERENČNA ORIENTACIJA]\n")
print(orientation[, .(
  n_sites = .N,
  n_lake_allele_reference = sum(lake_is_reference),
  n_stream_allele_reference = sum(stream_is_reference),
  n_lake_allele_not_observed = sum(!lake_allele_observed),
  n_stream_allele_not_observed = sum(!stream_allele_observed)
), by = .(locus, display_region)])
cat("\n[RAZREDI PO POPULACIJAH]\n")
print(class_counts)
cat("\n[OCENJENE FREKVENCE RAZREDOV]\n")
print(pair_frequency)
cat("\n[VMESNI RAZRED: REFERENČNO ALELNO RAVNOTEŽJE]\n")
print(balance)
cat("\n[IZHOD]", output_dir, "\n")
