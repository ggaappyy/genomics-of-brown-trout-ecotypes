source("baypass_utils.R")

# Read Omega from the real run
omega <- as.matrix(read.table("c2_8pops_run2_mat_omega.out"))

# Read the posterior mean Beta(pi) parameters
pi.beta.coef <- read.table(
  "c2_8pops_run2_summary_beta_params.out",
  header = TRUE
)$Mean

# Recover allele count/sample size structure from original BayPass geno
dat <- geno2YN("baypass_8pops.geno")

# Simulate POD
simu <- simulate.baypass(
  omega.mat   = omega,
  nsnp        = 50000,
  sample.size = dat$NN,
  beta.pi     = pi.beta.coef,
  pi.maf      = 0,
  suffix      = "8pops_pod"
)