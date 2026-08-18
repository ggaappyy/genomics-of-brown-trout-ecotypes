#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop(paste(
    "Uporaba: Rscript annotate_replicated_candidate_snps.R BASE",
    "all_stringent_candidate_loci_biomart_regions_mart_export.txt",
    "[priority_6_biomart_export.txt]"
  ))
}

base <- normalizePath(args[[1]], mustWork = TRUE)
all_biomart_file <- normalizePath(args[[2]], mustWork = TRUE)
priority_biomart_file <- if (length(args) >= 3L) normalizePath(args[[3]], mustWork = TRUE) else NA_character_

result_dir <- file.path(base, "ecotype_snp_validation_corrected", "results")
target_dir <- file.path(base, "ecotype_snp_validation_corrected", "followup_targets")
output_dir <- file.path(base, "ecotype_snp_validation_corrected", "functional_annotation")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

strict_file <- file.path(result_dir, "stringent_143_replicated_candidate_snps.tsv")
regions_file <- file.path(target_dir, "all_stringent_candidate_loci_annotation_regions.tsv")
priority_file <- file.path(target_dir, "priority_6_multimarker_loci.tsv")

strict <- fread(strict_file)
regions <- fread(regions_file)
priority <- fread(priority_file)

if (nrow(strict) != 143L) stop("Pričakovanih je 143 strogih kandidatnih SNP-jev")
if (uniqueN(regions$cluster_label) != 36L) stop("Pričakovanih je 36 kandidatnih lokusov")

read_biomart <- function(file) {
  x <- fread(file, na.strings = c("", "NA"))
  required <- c(
    "Gene stable ID", "Gene name", "Gene start (bp)", "Gene end (bp)",
    "Strand", "Chromosome/scaffold name", "Human gene stable ID", "Human gene name",
    "Human orthology confidence [0 low, 1 high]",
    "%id. target Human gene identical to query gene",
    "%id. query gene identical to target Human gene"
  )
  if (!all(required %in% names(x))) {
    stop("BioMart izvoz nima pričakovanih stolpcev: ", file)
  }
  x[, .(
    trout_gene_id = as.character(`Gene stable ID`),
    trout_gene_name = as.character(`Gene name`),
    gene_start = as.integer(`Gene start (bp)`),
    gene_end = as.integer(`Gene end (bp)`),
    strand = as.integer(Strand),
    chromosome = sub("^chr", "", as.character(`Chromosome/scaffold name`)),
    human_gene_id = as.character(`Human gene stable ID`),
    human_gene_name = as.character(`Human gene name`),
    orthology_confidence = as.integer(`Human orthology confidence [0 low, 1 high]`),
    pct_identity_human_to_trout = as.numeric(`%id. target Human gene identical to query gene`),
    pct_identity_trout_to_human = as.numeric(`%id. query gene identical to target Human gene`)
  )]
}

genes_all_orthologs <- read_biomart(all_biomart_file)
genes_all_orthologs[, mean_pct_identity := rowMeans(
  cbind(pct_identity_human_to_trout, pct_identity_trout_to_human), na.rm = TRUE
)]
genes_all_orthologs[!is.finite(mean_pct_identity), mean_pct_identity := NA_real_]
genes_all_orthologs[, `:=`(
  has_trout_name = !is.na(trout_gene_name) & nzchar(trout_gene_name),
  has_human_ortholog = !is.na(human_gene_id) & nzchar(human_gene_id),
  high_confidence_human_ortholog = orthology_confidence == 1L &
    !is.na(human_gene_id) & nzchar(human_gene_id)
)]

# Preserve the complete many-to-many orthology table, but select one transparent
# representative ortholog per trout gene for the compact SNP table.
genes <- copy(genes_all_orthologs)
genes[, identity_sort := fifelse(is.na(mean_pct_identity), -Inf, mean_pct_identity)]
setorder(
  genes, trout_gene_id,
  -high_confidence_human_ortholog, -has_human_ortholog, -identity_sort,
  human_gene_id
)
genes <- genes[, .SD[1L], by = trout_gene_id]
genes[, identity_sort := NULL]
genes[, display_gene := fifelse(
  has_trout_name, trout_gene_name,
  fifelse(high_confidence_human_ortholog & !is.na(human_gene_name),
          paste0(human_gene_name, " (human orthologue)"), NA_character_)
)]

regions[, chromosome := sub("^chr", "", cluster_chr)]
strict[, chromosome := sub("^chr", "", chr)]

# Assign BioMart genes to the candidate locus whose +/-50-kb query interval
# contains or intersects the gene.
genes_by_locus <- rbindlist(lapply(seq_len(nrow(regions)), function(i) {
  z <- regions[i]
  g <- genes[
    chromosome == z$chromosome &
      gene_end >= z$annotation_start & gene_start <= z$annotation_end
  ]
  if (!nrow(g)) return(NULL)
  g[, `:=`(
    cluster_label = z$cluster_label,
    display_region = z$display_region,
    cluster_start = z$cluster_start,
    cluster_end = z$cluster_end,
    annotation_start = z$annotation_start,
    annotation_end = z$annotation_end,
    overlaps_core_interval = gene_end >= z$cluster_start & gene_start <= z$cluster_end
  )]
  g
}), use.names = TRUE, fill = TRUE)

annotate_one_snp <- function(s) {
  g <- genes_by_locus[cluster_label == s$cluster_label]
  if (!nrow(g)) {
    return(data.table(
      MRK = s$MRK, cluster_label = s$cluster_label,
      trout_gene_id = NA_character_, snp_gene_relation = "no_gene_within_50kb",
      distance_to_gene_bp = NA_integer_
    ))
  }
  g[, distance_to_gene_bp := fifelse(
    s$pos >= gene_start & s$pos <= gene_end, 0L,
    pmin(abs(s$pos - gene_start), abs(s$pos - gene_end))
  )]
  if (any(g$distance_to_gene_bp == 0L)) {
    selected <- g[distance_to_gene_bp == 0L]
    selected[, snp_gene_relation := "overlapping_gene"]
  } else {
    minimum <- min(g$distance_to_gene_bp)
    if (minimum > 50000L) {
      return(data.table(
        MRK = s$MRK, cluster_label = s$cluster_label,
        trout_gene_id = NA_character_, snp_gene_relation = "no_gene_within_50kb",
        distance_to_gene_bp = NA_integer_
      ))
    }
    selected <- g[distance_to_gene_bp == minimum]
    selected[, snp_gene_relation := "nearest_gene_within_50kb"]
  }
  selected[, .(
    MRK = s$MRK, cluster_label = s$cluster_label,
    trout_gene_id, snp_gene_relation, distance_to_gene_bp
  )]
}

links <- rbindlist(lapply(seq_len(nrow(strict)), function(i) annotate_one_snp(strict[i])))
links <- merge(
  links,
  strict[, .(
    MRK, cluster_label, display_region, chr, pos, C2, stringent_rank,
    min_abs_delta, mean_abs_delta, lake_enriched_allele,
    stream_enriched_allele, in_49_regions_gt15, in_8_regions_ge50
  )],
  by = c("MRK", "cluster_label"), all.x = TRUE
)
links <- merge(
  links,
  genes[, .(
    trout_gene_id, trout_gene_name, gene_start, gene_end, strand,
    human_gene_id, human_gene_name, orthology_confidence,
    pct_identity_human_to_trout, pct_identity_trout_to_human,
    display_gene, has_trout_name, high_confidence_human_ortholog
  )],
  by = "trout_gene_id", all.x = TRUE
)

# One compact annotation per SNP. Direct overlap outranks proximity; remaining
# ties favour a named trout gene and then a high-confidence human orthologue.
links[, relation_priority := fifelse(
  snp_gene_relation == "overlapping_gene", 1L,
  fifelse(snp_gene_relation == "nearest_gene_within_50kb", 2L, 3L)
)]
setorder(
  links, MRK, relation_priority, distance_to_gene_bp,
  -has_trout_name, -high_confidence_human_ortholog, trout_gene_id
)
primary <- links[, .SD[1L], by = MRK]
setorder(primary, stringent_rank)

gene_summary <- links[
  !is.na(trout_gene_id) &
    snp_gene_relation %in% c("overlapping_gene", "nearest_gene_within_50kb"),
  .(
    cluster_label = first(cluster_label),
    display_region = first(display_region),
    trout_gene_name = first(trout_gene_name),
    human_gene_name = first(human_gene_name),
    orthology_confidence = first(orthology_confidence),
    display_gene = first(display_gene),
    gene_start = first(gene_start), gene_end = first(gene_end),
    n_linked_stringent_snps = uniqueN(MRK),
    n_overlapping_snps = uniqueN(MRK[snp_gene_relation == "overlapping_gene"]),
    n_nearest_snps = uniqueN(MRK[snp_gene_relation == "nearest_gene_within_50kb"]),
    best_stringent_rank = min(stringent_rank),
    maximum_min_abs_delta = max(min_abs_delta),
    median_min_abs_delta = median(min_abs_delta),
    maximum_C2 = max(C2)
  ),
  by = trout_gene_id
]
setorder(
  gene_summary, -n_overlapping_snps, -n_linked_stringent_snps,
  best_stringent_rank, -maximum_min_abs_delta
)
gene_summary[, candidate_gene_rank := .I]

priority_labels <- priority$cluster_label
priority_inventory <- genes_by_locus[cluster_label %in% priority_labels]
priority_inventory[, priority_order := match(cluster_label, priority_labels)]
setorder(priority_inventory, priority_order, gene_start)

if (!is.na(priority_biomart_file)) {
  priority_export <- read_biomart(priority_biomart_file)
  audit <- data.table(
    metric = c(
      "unique_genes_all_export", "unique_genes_priority_export",
      "unique_genes_assigned_to_priority_windows_from_all_export",
      "priority_export_genes_missing_from_all_export"
    ),
    value = c(
      uniqueN(genes_all_orthologs$trout_gene_id),
      uniqueN(priority_export$trout_gene_id),
      uniqueN(priority_inventory$trout_gene_id),
      uniqueN(setdiff(priority_export$trout_gene_id, genes_all_orthologs$trout_gene_id))
    )
  )
} else {
  audit <- data.table(metric = "unique_genes_all_export", value = uniqueN(genes_all_orthologs$trout_gene_id))
}

fwrite(genes_all_orthologs,
       file.path(output_dir, "biomart_all_genes_all_human_orthologs.tsv"), sep = "\t")
fwrite(genes_by_locus,
       file.path(output_dir, "candidate_loci_gene_inventory_50kb.tsv"), sep = "\t")
fwrite(priority_inventory,
       file.path(output_dir, "priority_6_loci_gene_inventory_50kb.tsv"), sep = "\t")
fwrite(links,
       file.path(output_dir, "stringent_143_snp_gene_links_long.tsv"), sep = "\t")
fwrite(primary,
       file.path(output_dir, "stringent_143_snp_primary_gene_annotation.tsv"), sep = "\t")
fwrite(gene_summary,
       file.path(output_dir, "candidate_gene_priority_summary.tsv"), sep = "\t")
fwrite(audit, file.path(output_dir, "biomart_annotation_audit.tsv"), sep = "\t")

cat("[AUDIT BIOMART]\n")
print(audit)
cat("\n[143 SNP-JEV]\n")
cat("Neposredno znotraj gena:", uniqueN(primary[snp_gene_relation == "overlapping_gene", MRK]), "\n")
cat("Najbližji gen znotraj 50 kb:", uniqueN(primary[snp_gene_relation == "nearest_gene_within_50kb", MRK]), "\n")
cat("Brez gena znotraj 50 kb:", uniqueN(primary[snp_gene_relation == "no_gene_within_50kb", MRK]), "\n")
cat("\n[NAJVIŠJE UVRŠČENI KANDIDATNI GENI]\n")
print(gene_summary[seq_len(min(nrow(gene_summary), 25L)), .(
  candidate_gene_rank, display_region, trout_gene_id, trout_gene_name,
  human_gene_name, orthology_confidence, n_linked_stringent_snps,
  n_overlapping_snps, n_nearest_snps, best_stringent_rank,
  maximum_min_abs_delta
)])
cat("\n[PRIMARNIH ŠEST LOKUSOV]\n")
print(primary[cluster_label %in% priority_labels, .(
  n_snps = .N,
  n_overlapping_gene = sum(snp_gene_relation == "overlapping_gene"),
  n_nearest_gene = sum(snp_gene_relation == "nearest_gene_within_50kb"),
  n_without_gene_50kb = sum(snp_gene_relation == "no_gene_within_50kb"),
  primary_gene_labels = paste(sort(unique(na.omit(display_gene))), collapse = ", ")
), by = .(cluster_label, display_region)])
cat("\n[IZHOD]", output_dir, "\n")
