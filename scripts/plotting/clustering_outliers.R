#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

# =========================================================
# SETTINGS
# =========================================================

real_file <- "c2_8pops_run2_summary_contrast.out"
pod_file  <- "c2_8pops_POD_summary_contrast.out"
map_file  <- "baypass_8pops.map"

outdir <- "viz/clusters"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Max distance (bp) allowed between consecutive hit SNPs
# for them to belong to the same cluster
cluster_gap <- 100000

# Minimum number of SNPs above the 99.99% POD threshold required for a
# dissertation candidate region.
min_region_snps <- 15L

# =========================================================
# HELPER: cluster nearby SNPs
# =========================================================

cluster_hits <- function(dt, gap_bp = 100000) {
  dt <- copy(dt)
  if (nrow(dt) == 0) return(dt[, cluster_id := integer(0)])

  setorder(dt, chr_num, pos)

  dt[, prev_pos := shift(pos), by = chr]
  dt[, new_cluster := fifelse(is.na(prev_pos) | (pos - prev_pos > gap_bp), 1L, 0L)]
  dt[, cluster_id := cumsum(new_cluster)]

  dt[]
}

# =========================================================
# READ INPUT
# =========================================================

real.c2 <- fread(real_file)
pod.c2  <- fread(pod_file)
map     <- fread(map_file, header = FALSE)

if (ncol(map) < 2) {
  stop("baypass_8pops.map must contain at least 2 columns: chr and pos")
}

map <- map[, .(
  chr = as.character(V1),
  pos = as.integer(V2)
)]
map[, MRK := .I]

# =========================================================
# MERGE MAP
# =========================================================

real.c2[, MRK := as.integer(MRK)]
pod.c2[,  MRK := as.integer(MRK)]

real.c2 <- merge(real.c2, map, by = "MRK", all.x = TRUE)
pod.c2  <- merge(pod.c2,  map, by = "MRK", all.x = TRUE)

real.c2 <- real.c2[!is.na(chr) & !is.na(pos)]
pod.c2  <- pod.c2[!is.na(chr) & !is.na(pos)]

real.c2[, chr_num := suppressWarnings(as.integer(gsub("^chr", "", chr)))]
pod.c2[,  chr_num := suppressWarnings(as.integer(gsub("^chr", "", chr)))]

real.c2 <- real.c2[!is.na(chr_num)]
pod.c2  <- pod.c2[!is.na(chr_num)]

# =========================================================
# POD THRESHOLDS
# =========================================================

thr_999  <- quantile(pod.c2$C2, probs = 0.999,  na.rm = TRUE)
thr_9999 <- quantile(pod.c2$C2, probs = 0.9999, na.rm = TRUE)

cat("POD thresholds:\n")
cat("  99.9%  =", round(thr_999,  6), "\n")
cat("  99.99% =", round(thr_9999, 6), "\n\n")

# =========================================================
# FLAG HITS
# =========================================================

real.c2[, is_hit_999  := C2 >= thr_999]
real.c2[, is_hit_9999 := C2 >= thr_9999]

hits_999  <- real.c2[is_hit_999  == TRUE]
hits_9999 <- real.c2[is_hit_9999 == TRUE]

# =========================================================
# CLUSTER HITS
# =========================================================

hits_999  <- cluster_hits(hits_999,  gap_bp = cluster_gap)
hits_9999 <- cluster_hits(hits_9999, gap_bp = cluster_gap)

# make cluster IDs prettier within each threshold set
if (nrow(hits_999) > 0) {
  hits_999[, cluster_label := sprintf("cl%03d", match(cluster_id, unique(cluster_id)))]
}
if (nrow(hits_9999) > 0) {
  hits_9999[, cluster_label := sprintf("cl%03d", match(cluster_id, unique(cluster_id)))]
}

# =========================================================
# SUMMARIZE CLUSTERS
# =========================================================

summarize_clusters <- function(dt) {
  if (nrow(dt) == 0) {
    return(data.table(
      cluster_label = character(),
      chr = character(),
      chr_num = integer(),
      start = integer(),
      end = integer(),
      width_bp = integer(),
      n_snps = integer(),
      peak_pos = integer(),
      max_C2 = numeric(),
      mean_C2 = numeric(),
      median_C2 = numeric(),
      snp_positions = character(),
      marker_ids = character()
    ))
  }

  dt[, .(
    start        = min(pos, na.rm = TRUE),
    end          = max(pos, na.rm = TRUE),
    width_bp     = max(pos, na.rm = TRUE) - min(pos, na.rm = TRUE) + 1L,
    n_snps       = .N,
    peak_pos     = pos[which.max(C2)],
    max_C2       = max(C2, na.rm = TRUE),
    mean_C2      = mean(C2, na.rm = TRUE),
    median_C2    = median(C2, na.rm = TRUE),
    snp_positions = paste(pos, collapse = ","),
    marker_ids    = paste(MRK, collapse = ",")
  ), by = .(cluster_label, chr, chr_num)][order(chr_num, start)]
}

clusters_999  <- summarize_clusters(hits_999)
clusters_9999 <- summarize_clusters(hits_9999)
strong_clusters_9999 <- clusters_9999[n_snps >= min_region_snps]

# =========================================================
# ADD BIOMART REGION FORMAT
# =========================================================

clusters_999[,  biomart_region := sprintf("%s:%d:%d", chr_num, start, end)]
clusters_9999[, biomart_region := sprintf("%s:%d:%d", chr_num, start, end)]

# =========================================================
# WRITE OUTPUTS
# =========================================================

# SNP-level hit tables
fwrite(
  hits_999[order(chr_num, pos)],
  file.path(outdir, "baypass_hits_999_clustered.tsv"),
  sep = "\t"
)

fwrite(
  hits_9999[order(chr_num, pos)],
  file.path(outdir, "baypass_hits_9999_clustered.tsv"),
  sep = "\t"
)

# Cluster summaries
fwrite(
  clusters_999,
  file.path(outdir, "baypass_clusters_999.tsv"),
  sep = "\t"
)

fwrite(
  clusters_9999,
  file.path(outdir, "baypass_clusters_9999.tsv"),
  sep = "\t"
)

fwrite(
  strong_clusters_9999,
  file.path(outdir, "baypass_clusters_9999_min15snps.tsv"),
  sep = "\t"
)

# Biomart-only lists
fwrite(
  clusters_999[, .(biomart_region)],
  file.path(outdir, "baypass_clusters_999.biomart.txt"),
  sep = "\t",
  col.names = FALSE
)

fwrite(
  clusters_9999[, .(biomart_region)],
  file.path(outdir, "baypass_clusters_9999.biomart.txt"),
  sep = "\t",
  col.names = FALSE
)

# =========================================================
# REPORT
# =========================================================

cat("Cluster gap used:", cluster_gap, "bp\n\n")

cat("99.9% hits:\n")
cat("  SNPs     :", nrow(hits_999), "\n")
cat("  clusters :", nrow(clusters_999), "\n\n")

cat("99.99% hits:\n")
cat("  SNPs     :", nrow(hits_9999), "\n")
cat("  clusters :", nrow(clusters_9999), "\n\n")
cat("Candidate regions with at least", min_region_snps, "SNPs:",
    nrow(strong_clusters_9999), "\n\n")

cat("Files written to:\n")
cat("  ", file.path(outdir, "baypass_hits_999_clustered.tsv"), "\n")
cat("  ", file.path(outdir, "baypass_hits_9999_clustered.tsv"), "\n")
cat("  ", file.path(outdir, "baypass_clusters_999.tsv"), "\n")
cat("  ", file.path(outdir, "baypass_clusters_9999.tsv"), "\n")
cat("  ", file.path(outdir, "baypass_clusters_999.biomart.txt"), "\n")
cat("  ", file.path(outdir, "baypass_clusters_9999.biomart.txt"), "\n")
