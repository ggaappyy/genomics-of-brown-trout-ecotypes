#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1L) normalizePath(args[[1]], mustWork = TRUE) else getwd()
input_file <- file.path(
  base, "ecotype_snp_validation_corrected", "results",
  "stringent_143_replicated_candidate_snps.tsv"
)
output_dir <- file.path(
  base, "ecotype_snp_validation_corrected", "functional_annotation"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

x <- fread(input_file)
if (nrow(x) != 143L) stop("Pričakovanih je 143 strogih kandidatnih SNP-jev")

x[, vcf_chrom := sub("^chr", "", chr)]
x[, vcf_ref := ref]
x[, vcf_alt := fifelse(major == ref, minor, fifelse(minor == ref, major, NA_character_))]

if (anyNA(x$vcf_alt)) {
  stop("Pri nekaterih SNP-jih referenčni alel ni niti major niti minor")
}
if (any(x$vcf_ref == x$vcf_alt)) stop("REF in ALT sta pri nekaterih SNP-jih enaka")
if (any(!grepl("^[ACGT]$", x$vcf_ref)) || any(!grepl("^[ACGT]$", x$vcf_alt))) {
  stop("V naboru so aleli, ki niso enobazni A/C/G/T SNP-ji")
}

vcf <- x[, .(
  `#CHROM` = vcf_chrom,
  POS = as.integer(pos),
  ID = paste0("MRK", MRK),
  REF = vcf_ref,
  ALT = vcf_alt,
  QUAL = ".",
  FILTER = "PASS",
  INFO = paste0(
    "LOCUS=", display_region,
    ";RANK=", stringent_rank,
    ";MIN_DELTA=", format(min_abs_delta, scientific = FALSE, trim = TRUE)
  )
)]

vcf_file <- file.path(output_dir, "stringent_143_candidates_fSalTru1.1.vep.vcf")
con <- file(vcf_file, open = "wt")
writeLines(c(
  "##fileformat=VCFv4.2",
  "##reference=fSalTru1.1",
  "##INFO=<ID=LOCUS,Number=1,Type=String,Description=Candidate locus>",
  "##INFO=<ID=RANK,Number=1,Type=Integer,Description=Replication rank>",
  "##INFO=<ID=MIN_DELTA,Number=1,Type=Float,Description=Minimum absolute allele-frequency difference across four pairs>"
), con)
write.table(vcf, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
close(con)

fwrite(
  x[, .(
    MRK, stringent_rank, cluster_label, display_region, chr, pos,
    vcf_chrom, vcf_ref, vcf_alt, major, minor,
    lake_enriched_allele, stream_enriched_allele,
    min_abs_delta, mean_abs_delta, C2
  )],
  file.path(output_dir, "stringent_143_candidates_vep_key.tsv"), sep = "\t"
)

cat("[VEP VCF]", vcf_file, "\n")
cat("SNP-ji:", nrow(vcf), "\n")
cat("Kromosomi:", uniqueN(vcf$`#CHROM`), "\n")
cat("REF/ALT preverjanje: OK\n")
