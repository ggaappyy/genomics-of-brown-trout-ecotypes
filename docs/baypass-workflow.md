# BayPass C2 workflow

This analysis tested a replicated lake-versus-stream ecotype contrast across four population pairs with BayPass 3.1. It used the full common SNP panel, not the thinned panels explored during method development.

## Population order and contrast

The eight populations were ordered as four adjacent lake-stream pairs:

1. Bohinj lake
2. Bohinj stream
3. Sweden lake
4. Sweden stream
5. Switzerland lake
6. Switzerland stream
7. Bled lake
8. Bled stream

The C2 contrast was:

```text
1 -1 1 -1 1 -1 1 -1
```

The population order is part of the model specification and must remain identical in the MAF manifest, BayPass genotype file, contrast file, and covariance matrix.

## 1. Full common SNP panel

Chromosome, position, major-allele, and minor-allele fields were collected from the global ANGSD/loco-pipe SNP outputs. The final analysis retained the full panel shared across all eight population-specific files (approximately 25.15 million SNPs).

Systematically thinned 5-kb, 1-kb, and 500-bp panels were evaluated during development but were not used for the final reported analysis.

## 2. Population-specific ANGSD runs

ANGSD was run separately for each population on exactly the same indexed SNP panel. The recorded options were:

```text
-GL 1
-doMajorMinor 3
-doMaf 1
-doCounts 1
-remove_bads 1
-only_proper_pairs 1
-minQ 20
-minMapQ 20
```

`-doMajorMinor 3` retained the allele coding supplied by the shared sites panel. Reads were evaluated against the *Salmo trutta* fSalTru1.1 reference assembly. Private BAM lists, paths, and population-level output files are not distributed.

## 3. BayPass input construction

[`prepare_baypass_counts.R`](../scripts/prepare_baypass_counts.R) intersects coordinates across the eight population MAF files, preserves the manifest population order, writes the BayPass allele-count matrix and map, and creates the ecotype contrast.

The recorded analysis reconstructed alternative-allele counts as `round(knownEM * 2 * nInd)` and reference-allele counts as the remainder. This approximation is documented because estimated allele frequencies are converted back to integer counts.

## 4. C2 model

The final retained real-data run used BayPass 3.1, output prefix `c2_8pops_run2`, and random seed 2. The private work diary records the following model inputs:

```text
BayPass genotype file: baypass_8pops.geno
contrast file:         ecotype_8pops.contrast
output prefix:         c2_8pops_run2
threads:               30
seed:                  2
```

BayPass command-line option names can differ between packaged builds. The executable's help output should be checked before reproducing the run; the analytical inputs and their order above are invariant.

## 5. Pseudo-observed data calibration

The final POD simulation used:

- the covariance matrix from `c2_8pops_run2_mat_omega.out`;
- posterior beta parameters from `c2_8pops_run2_summary_beta_params.out`;
- the sample-size structure recovered from `baypass_8pops.geno`;
- 50,000 simulated SNPs;
- `pi.maf = 0`;
- the BayPass-supplied functions `geno2YN()` and `simulate.baypass()`.

The upstream `baypass_utils.R` is not copied here. Obtain it with the matching BayPass release, then run [`simulate_baypass_pod.R`](../scripts/simulate_baypass_pod.R). The simulated genotype matrix must be analysed with the same ecotype contrast as the real data.

[`baypass_pod_thresholds.R`](../scripts/baypass_pod_thresholds.R) derives empirical C2 quantiles from the resulting POD summary. The observed final thresholds were:

| POD quantile | C2 threshold |
|---:|---:|
| 0.99 | 5.828522 |
| 0.999 | 9.547210 |

These values are reported for provenance. Reproduction should recalculate them from its own POD output rather than hard-code them.

## 6. Candidate regions and figures

Real-data C2 values were compared with the empirical POD distribution. Outlier SNPs were mapped back to genomic coordinates and nearby hits were clustered into candidate regions for Manhattan plots, regional gene annotation, and comparison with nucleotide diversity, Tajima's D, FST, PCAngsd, and local-PCA evidence.

The original plotting scripts are being parameterized before release. Manual filtering of candidate-region tables will be replaced by explicit command-line parameters.
