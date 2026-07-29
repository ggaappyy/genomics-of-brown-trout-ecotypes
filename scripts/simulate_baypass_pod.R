#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) {
  stop(
    "Usage: simulate_baypass_pod.R <baypass_utils.R> <omega.out> ",
    "<beta_params.out> <geno> <nsnp> <suffix>"
  )
}

utils_file <- args[[1]]
omega_file <- args[[2]]
beta_file <- args[[3]]
geno_file <- args[[4]]
nsnp <- as.integer(args[[5]])
suffix <- args[[6]]

if (!file.exists(utils_file)) stop("BayPass utility file not found: ", utils_file)
if (!is.finite(nsnp) || nsnp < 1) stop("nsnp must be a positive integer")

source(utils_file)
if (!all(c("geno2YN", "simulate.baypass") %in% ls())) {
  stop("The utility file must provide geno2YN() and simulate.baypass()")
}

omega <- as.matrix(read.table(omega_file, header = FALSE))
if (nrow(omega) != ncol(omega)) stop("Omega must be a square matrix")

beta_table <- read.table(beta_file, header = TRUE)
if (!"Mean" %in% names(beta_table)) stop("Beta-parameter file lacks a Mean column")
beta_pi <- beta_table$Mean

allele_counts <- geno2YN(geno_file)

set.seed(1)
simulate.baypass(
  omega.mat = omega,
  nsnp = nsnp,
  sample.size = allele_counts$NN,
  beta.pi = beta_pi,
  pi.maf = 0,
  suffix = suffix
)

message("Simulated ", nsnp, " POD SNPs; BayPass suffix: ", suffix)
