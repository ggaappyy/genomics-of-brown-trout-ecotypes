#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1L) normalizePath(args[[1]], mustWork = TRUE) else getwd()

map_file <- file.path(base, "baypass_8pops.map")
hits_file <- file.path(base, "c2_8pops_POD_hits_9999.tsv")
old_clustered_file <- file.path(base, "viz", "clusters", "baypass_hits_9999_clustered.tsv")
out_dir <- file.path(base, "viz", "clusters_corrected")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

max_gap_bp <- 100000L
strong_min_snps <- 50L

for (f in c(map_file, hits_file)) {
  if (!file.exists(f)) stop("Manjka vhodna datoteka: ", f)
}

# The map contains a real header. MRK=1 must therefore refer to the first data
# row (chr01:767), not to the header itself.
map <- fread(map_file, header = TRUE)
if (!all(c("chr", "pos") %in% names(map))) {
  stop("baypass_8pops.map mora imeti glavo s stolpcema chr in pos")
}
map <- map[, .(
  MRK = .I,
  corrected_chr = as.character(chr),
  corrected_pos = as.integer(pos)
)]
if (map[MRK == 1L, corrected_chr] != "chr01" || map[MRK == 1L, corrected_pos] != 767L) {
  warning("Prvi marker ni chr01:767; preveri, ali uporabljaš pričakovani zemljevid")
}

hits <- fread(hits_file)
required <- c("MRK", "CONTRAST", "C2", "log10(1/pval)")
if (!all(required %in% names(hits))) {
  stop("Datoteka zadetkov nima stolpcev: ", paste(setdiff(required, names(hits)), collapse = ", "))
}
hits[, MRK := as.integer(MRK)]
if (anyDuplicated(hits$MRK)) stop("MRK ni enoličen v 99,99-% zadetkih")

# Preserve old coordinates for an explicit audit, then replace them by the
# correct MRK-based coordinates.
if ("chr" %in% names(hits)) setnames(hits, "chr", "old_chr")
if ("pos" %in% names(hits)) setnames(hits, "pos", "old_pos")
if ("chr_num" %in% names(hits)) setnames(hits, "chr_num", "old_chr_num")
hits <- merge(hits, map, by = "MRK", all.x = TRUE, sort = FALSE)
if (anyNA(hits$corrected_chr) || anyNA(hits$corrected_pos)) {
  stop("Nekateri BayPass MRK nimajo koordinate v zemljevidu")
}
hits[, `:=`(
  chr = corrected_chr,
  pos = corrected_pos,
  chr_num = suppressWarnings(as.integer(sub("^chr", "", corrected_chr)))
)]
hits[, c("corrected_chr", "corrected_pos") := NULL]

if (all(c("old_chr", "old_pos") %in% names(hits))) {
  audit <- hits[, .(
    MRK, old_chr = as.character(old_chr), old_pos = as.integer(old_pos),
    corrected_chr = chr, corrected_pos = pos,
    same_coordinate = as.character(old_chr) == chr & as.integer(old_pos) == pos,
    position_difference_bp = fifelse(as.character(old_chr) == chr,
                                     pos - as.integer(old_pos), NA_integer_)
  )]
} else {
  audit <- hits[, .(MRK, corrected_chr = chr, corrected_pos = pos)]
}

# Re-cluster from scratch after coordinate correction. A new cluster begins on
# a new chromosome or when consecutive 99.99% hits are more than 100 kb apart.
setorder(hits, chr_num, pos, MRK)
hits[, prev_pos := shift(pos), by = chr]
hits[, new_cluster := as.integer(is.na(prev_pos) | (pos - prev_pos) > max_gap_bp)]
hits[, corrected_cluster_id := cumsum(new_cluster)]
hits[, corrected_cluster_label := sprintf("cl%03d", corrected_cluster_id)]

clusters <- hits[, .(
  chr = first(chr),
  chr_num = first(chr_num),
  start = min(pos),
  end = max(pos),
  width_bp = max(pos) - min(pos) + 1L,
  n_snps = .N,
  peak_pos = pos[which.max(C2)],
  max_C2 = max(C2),
  mean_C2 = mean(C2),
  median_C2 = median(C2),
  snp_positions = paste(pos, collapse = ","),
  marker_ids = paste(MRK, collapse = ",")
), by = .(cluster_id = corrected_cluster_id, cluster_label = corrected_cluster_label)]
clusters[, biomart_region := paste0(chr_num, ":", start, ":", end)]
setorder(clusters, chr_num, start)

strong <- clusters[n_snps >= strong_min_snps]

# Compare new and old cluster membership by MRK. If membership is unchanged,
# the original cl labels remain directly comparable despite corrected bounds.
membership_comparison <- data.table()
if (file.exists(old_clustered_file)) {
  old <- fread(old_clustered_file)[, .(
    MRK = as.integer(MRK), old_cluster_label = as.character(cluster_label)
  )]
  membership <- merge(
    hits[, .(MRK, corrected_cluster_label)], old,
    by = "MRK", all.x = TRUE
  )
  membership_comparison <- membership[, .(
    n_shared_hits = .N
  ), by = .(corrected_cluster_label, old_cluster_label)]
  membership_comparison[, n_corrected_cluster := sum(n_shared_hits), by = corrected_cluster_label]
  membership_comparison[, n_old_cluster := sum(n_shared_hits), by = old_cluster_label]
  membership_comparison[, proportion_of_corrected := n_shared_hits / n_corrected_cluster]
  membership_comparison[, proportion_of_old := n_shared_hits / n_old_cluster]
  setorder(membership_comparison, corrected_cluster_label, -n_shared_hits)
}

hits_out <- hits[, .(
  MRK, CONTRAST, C2, `log10(1/pval)`, chr, pos, chr_num,
  is_hit_999 = if ("is_hit_999" %in% names(hits)) is_hit_999 else NA,
  is_hit_9999 = if ("is_hit_9999" %in% names(hits)) is_hit_9999 else TRUE,
  emp_p = if ("emp_p" %in% names(hits)) emp_p else NA_real_,
  q_bh = if ("q_bh" %in% names(hits)) q_bh else NA_real_,
  prev_pos, new_cluster,
  cluster_id = corrected_cluster_id,
  cluster_label = corrected_cluster_label
)]

fwrite(audit, file.path(out_dir, "baypass_marker_coordinate_audit.tsv"), sep = "\t")
fwrite(hits_out, file.path(out_dir, "baypass_hits_9999_clustered.tsv"), sep = "\t")
fwrite(clusters, file.path(out_dir, "baypass_clusters_9999.tsv"), sep = "\t")
fwrite(strong, file.path(out_dir, "baypass_hits_9999_clustered_strong_n50.tsv"), sep = "\t")
if (nrow(membership_comparison)) {
  fwrite(membership_comparison,
         file.path(out_dir, "old_vs_corrected_cluster_membership.tsv"), sep = "\t")
}
fwrite(strong[, .(biomart_region)],
       file.path(out_dir, "baypass_strong_n50_biomart_regions.txt"),
       sep = "\t", col.names = FALSE)

cat("[OK] Pravilno preslikani 99,99-% zadetki:", nrow(hits_out), "\n")
cat("[OK] Vse popravljene gruče:", nrow(clusters), "\n")
cat("[OK] Močne gruče z najmanj", strong_min_snps, "SNP-ji:", nrow(strong), "\n\n")
print(strong[, .(cluster_label, chr, start, end, width_bp, n_snps, peak_pos, max_C2)])

if (nrow(membership_comparison)) {
  cat("\n[PREVERJANJE] Popravljene gruče, ki vsebujejo stare zadetke cl555:\n")
  print(membership_comparison[old_cluster_label == "cl555"])
}
cat("\n[IZHOD] ", out_dir, "\n", sep = "")
