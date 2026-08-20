#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1L) normalizePath(args[[1]], mustWork = TRUE) else getwd()

old_file <- file.path(base, "viz", "clusters", "baypass_hits_9999_clustered.tsv")
new_file <- file.path(base, "viz", "clusters_corrected", "baypass_hits_9999_clustered.tsv")
out_dir <- file.path(base, "viz", "clusters_corrected", "audit")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

old <- fread(old_file)[, .(
  MRK = as.integer(MRK),
  old_cluster = as.character(cluster_label),
  old_chr = as.character(chr),
  old_pos = as.integer(pos)
)]
new <- fread(new_file)[, .(
  MRK = as.integer(MRK),
  new_cluster = as.character(cluster_label),
  new_chr = as.character(chr),
  new_pos = as.integer(pos)
)]

if (anyDuplicated(old$MRK) || anyDuplicated(new$MRK)) stop("MRK mora biti enoličen")
if (!setequal(old$MRK, new$MRK)) stop("Stari in novi tabeli nimata istega nabora MRK")

old_counts <- old[, .(
  old_n = .N,
  old_chr = first(old_chr),
  old_start = min(old_pos),
  old_end = max(old_pos)
), by = old_cluster]

new_counts <- new[, .(
  new_n = .N,
  new_chr = first(new_chr),
  new_start = min(new_pos),
  new_end = max(new_pos)
), by = new_cluster]

membership <- merge(old, new, by = "MRK", sort = FALSE)
crosswalk <- membership[, .(n_shared = .N), by = .(old_cluster, new_cluster)]
crosswalk <- merge(crosswalk, old_counts, by = "old_cluster", all.x = TRUE)
crosswalk <- merge(crosswalk, new_counts, by = "new_cluster", all.x = TRUE)
crosswalk[, `:=`(
  proportion_old_retained = n_shared / old_n,
  proportion_new_from_old = n_shared / new_n,
  old_strong_n15 = old_n >= 15L,
  new_strong_n15 = new_n >= 15L,
  old_strong_n50 = old_n >= 50L,
  new_strong_n50 = new_n >= 50L
)]
crosswalk[, membership_relation := fifelse(
  n_shared == old_n & n_shared == new_n, "identical",
  fifelse(n_shared == old_n & new_n > old_n, "old cluster merged into larger new cluster",
  fifelse(n_shared == new_n & old_n > new_n, "new cluster split from old cluster", "partial overlap"))
)]
setorder(crosswalk, new_chr, new_start, -n_shared)

old_sources_per_new <- crosswalk[, .(
  n_old_sources = .N,
  old_sources = paste0(old_cluster, " (", n_shared, "/", old_n, ")", collapse = "; "),
  all_membership_identical = all(membership_relation == "identical")
), by = .(new_cluster, new_n, new_chr, new_start, new_end, new_strong_n15, new_strong_n50)]

new_targets_per_old <- crosswalk[, .(
  n_new_targets = .N,
  new_targets = paste0(new_cluster, " (", n_shared, "/", new_n, ")", collapse = "; "),
  all_membership_identical = all(membership_relation == "identical")
), by = .(old_cluster, old_n, old_chr, old_start, old_end, old_strong_n15, old_strong_n50)]

strong15_audit <- crosswalk[old_strong_n15 | new_strong_n15]
strong50_audit <- crosswalk[old_strong_n50 | new_strong_n50]

newly_strong <- old_sources_per_new[
  new_strong_n15 == TRUE & new_cluster %in%
    crosswalk[, .(all_old_below_15 = all(old_n < 15L)), by = new_cluster][all_old_below_15 == TRUE, new_cluster]
]

changed_strong15 <- strong15_audit[membership_relation != "identical" | old_strong_n15 != new_strong_n15]
changed_strong50 <- strong50_audit[membership_relation != "identical" | old_strong_n50 != new_strong_n50]

fwrite(crosswalk, file.path(out_dir, "all_cluster_crosswalk_by_MRK.tsv"), sep = "\t")
fwrite(strong15_audit, file.path(out_dir, "strong_n15_crosswalk.tsv"), sep = "\t")
fwrite(strong50_audit, file.path(out_dir, "strong_n50_crosswalk.tsv"), sep = "\t")
fwrite(old_sources_per_new, file.path(out_dir, "new_clusters_with_old_sources.tsv"), sep = "\t")
fwrite(new_targets_per_old, file.path(out_dir, "old_clusters_with_new_targets.tsv"), sep = "\t")

cat("Stare gruče >=15:", sum(old_counts$old_n >= 15L), "\n")
cat("Nove gruče >=15:", sum(new_counts$new_n >= 15L), "\n")
cat("Stare gruče >=50:", sum(old_counts$old_n >= 50L), "\n")
cat("Nove gruče >=50:", sum(new_counts$new_n >= 50L), "\n\n")

cat("SPREMEMBE MED REGIJAMI >=15\n")
if (nrow(changed_strong15)) print(changed_strong15) else cat("Ni sprememb članstva.\n")

cat("\nNOVE REGIJE, KI SO PRAG 15 DOSEGLE IZ STARIH ŠIBKEJŠIH GRUČ\n")
if (nrow(newly_strong)) print(newly_strong) else cat("Ni takšnih regij.\n")

cat("\nAUDIT OSMIH REGIJ >=50\n")
print(strong50_audit[, .(
  old_cluster, old_n, new_cluster, new_n, n_shared,
  membership_relation, old_chr, old_start, old_end, new_chr, new_start, new_end
)])

cat("\nIzhodi:", out_dir, "\n")
