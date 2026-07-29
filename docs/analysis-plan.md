# Analysis plan

This document maps the doctoral research methodology to reproducible workflow modules. Exact upstream parameters are preserved in sanitized configuration files; private sample identifiers and paths remain outside the repository.

## 1. Data receipt and integrity

- Receive paired-end FASTQ files from the sequencing provider.
- Verify supplied checksums after every transfer or copy.
- Store primary data and backups on access-controlled storage.
- Record sequencing batch in the private sample sheet so batch effects can be assessed without publishing sample-level metadata.

## 2. Read quality control

- Inspect raw reads with FastQC and aggregate reports with MultiQC.
- Examine base quality, GC content, duplication, and adapter content.
- Apply adapter and low-quality-base trimming only when supported by QC findings; record the decision and parameters.

## 3. Alignment and BAM processing

- Align paired-end reads to the *Salmo trutta* fSalTru1.2 reference assembly (`GCA_901001165.2`) with BWA.
- Coordinate-sort alignments and convert to BAM.
- Mark PCR duplicates with Picard, retain the marked alignments, and re-index with SAMtools.
- Retain alignments with MAPQ >= 1 in the archival processed BAM used as input for lcWGS analyses.
- Assess mapping quality and coverage with Qualimap and MultiQC.


## 4. Genotype-likelihood framework

Use ANGSD rather than deterministic genotype calls to propagate lcWGS uncertainty. The documented core filters are:

- genotype-likelihood model: SAMtools (`-GL 1`)
- minimum base quality: 20
- minimum mapping quality: 20
- minimum individual depth at a locus: 1
- minimum proportion of covered individuals: 0.70
- minimum minor-allele frequency: 0.01
- SNP likelihood threshold: p <= 1e-6
- remove reads marked as bad
- retain properly paired reads
- depth limits derived from the empirical site-depth distribution

Record the software version, complete command, sample set, and derived depth thresholds for every run.

## 5. Population-genomic analyses

Planned modules:

1. Genotype-likelihood and allele-frequency outputs: BEAGLE likelihoods, MAF, depth, allele counts, IBS, and covariance.
2. A reduced marker set made by retaining every 100th SNP for population-structure analyses; retain the full set for differentiation and selection analyses.
3. Individual and population heterozygosity.
4. PCA with PCAngsd.
5. Ancestry-component modelling with Ohana across K = 2–8 and model comparison using BIC; the reported pairwise BIC tables compare K = 2–4.
6. Pairwise and windowed FST from ANGSD/realSFS.
7. Nucleotide diversity and Tajima's D genome-wide and in non-overlapping 10-kb windows.
8. Local PCA with lostruct using 100-SNP windows, three retained local PCs, six MDS axes, and an outlier threshold of z > 3.
9. Complementary selection scans:
   - PCAngsd selection/LRT and SNP-weight evidence;
   - BayPass core/XtX and C2 analyses of the full common SNP panel, three independent seeds, and pseudo-observed-data calibration with 50,000 neutral SNPs.
10. Intersection of supported candidate SNPs, clustering of nearby hits into candidate regions, and comparison with FST and local-structure evidence.
11. Functional annotation and enrichment using documented reference releases and reproducible identifier mappings.

## 6. Reproducibility requirements

- Every module must declare its software environment.
- Randomized analyses must record seeds and use independent replicates where required.
- Outputs must be derivable from inputs and configuration; manual spreadsheet edits are not pipeline steps.
- Figures should be generated from version-controlled scripts.
- Web-tool steps must record input file construction, database/release date, parameters, and exported output format.
- Synthetic or public miniature inputs should be used for automated tests.

## 7. Workflow provenance and implementation notes

Read processing used grenepipe `v0.15.0` at commit `53912b0749f90c7c29ecde2855657318e1269020`. Population-genomic analysis used loco-pipe commit `fcef965951f29afd7f4420312d7dc88f706b6f12`, described by Git as `v0.1.0-62-gfcef965`.

loco-pipe was run once on all four population pairs together and once for each pair separately. The all-population configuration, the shared standard pairwise configuration, and the distinct Bled pairwise configuration are stored under `config/`.

The private work diary documents repeated exploratory runs and debugging. Only reusable, parameterized logic is promoted to this repository. Current curated utilities include:

- `scripts/pcangsd_window_scan.R` for fixed-width aggregation of mapped PCAngsd selection p-values;
- `scripts/prepare_baypass_counts.R` for consistent population ordering, shared-coordinate matching, count-matrix preparation, map output, and the lake-versus-stream contrast;
- `scripts/simulate_baypass_pod.R` for reproducing the final 50,000-SNP pseudo-observed dataset from the real-data covariance and beta parameters;
- `scripts/baypass_pod_thresholds.R` for empirical C2 thresholds from pseudo-observed data.

BayPass count preparation reconstructs allele counts by rounding `knownEM * 2*nInd`. This is an approximation inherited from the recorded analysis and must be disclosed. Direct allele counts should replace it if a validated ANGSD output provides them.
