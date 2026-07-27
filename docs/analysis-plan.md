# Analysis plan

This document maps the doctoral research methodology to reproducible workflow modules. Exact parameters belong in version-controlled configuration files; private sample identifiers and paths belong in ignored local files.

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

- Align paired-end reads to *Salmo trutta* fSalTru1.2 (GCA_901001165.2) with BWA.
- Coordinate-sort alignments and convert to BAM.
- Mark PCR duplicates with Picard and re-index with SAMtools.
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
2. A reduced marker set made by systematic thinning for exploratory population-structure analyses; retain the full set for differentiation and selection analyses.
3. Individual and population heterozygosity.
4. PCA with PCAngsd.
5. Ancestry-component modelling with Ohana across K = 2–8 and model comparison using BIC.
6. Pairwise and windowed FST from ANGSD/realSFS.
7. Nucleotide diversity and Tajima's D genome-wide and in non-overlapping 10-kb windows.
8. Local PCA with lostruct using SNP-count windows, followed by MDS and outlier detection.
9. Complementary selection scans:
   - PCAngsd selection/LRT and SNP-weight evidence;
   - BayPass core/C2 models, replicate runs, and pseudo-observed-data calibration.
10. Intersection of supported candidate SNPs, clustering of nearby hits into candidate regions, and comparison with FST and local-structure evidence.
11. Functional annotation and enrichment using documented reference releases and reproducible identifier mappings.

## 6. Reproducibility requirements

- Every module must declare its software environment.
- Randomized analyses must record seeds and use independent replicates where required.
- Outputs must be derivable from inputs and configuration; manual spreadsheet edits are not pipeline steps.
- Figures should be generated from version-controlled scripts.
- Web-tool steps must record input file construction, database/release date, parameters, and exported output format.
- Synthetic or public miniature inputs should be used for automated tests.

