# Genomics of brown trout ecotypes

Reproducible workflow for low-coverage whole-genome sequencing (lcWGS) analyses of brown trout (*Salmo trutta*) ecotypes.

This repository documents the computational procedure used to move from raw paired-end reads to quality-controlled alignments and downstream population-genomic analyses. It contains workflow code, configuration templates, environment definitions, and documentation only. Raw or processed biological data are intentionally excluded.

## Scope

The analysis has two main layers:

1. **Read processing and alignment** — checksum verification, FastQC/MultiQC, optional adapter and quality trimming, alignment to the *Salmo trutta* fSalTru1.2 reference genome, duplicate marking, alignment filtering, indexing, and Qualimap QC.
2. **lcWGS population genomics** — genotype-likelihood analyses with ANGSD and related tools, including SNP identification, heterozygosity, PCA, ancestry modelling, FST, nucleotide diversity, Tajima's D, local PCA, and complementary selection scans.

Core QC, alignment, duplicate-marking, filtering, indexing, and reporting steps are represented by the Snakemake scaffold. Checksum verification, conditional trimming, and the downstream population-genomic modules are documented but still need to be connected as the original server-side scripts are imported and reviewed.

## Repository layout

```text
config/                 Example configuration and sample sheet
docs/                   Pipeline design, methods map, and migration checklist
workflow/
  Snakefile             Workflow entry point
  envs/                 Reproducible Conda environments
  rules/                Modular Snakemake rules
  scripts/              Version-controlled analysis scripts
profiles/slurm/         Portable SLURM profile template
results/                Generated locally; ignored by Git
logs/                   Generated locally; ignored by Git
```

## Quick start

1. Copy the example configuration files:

   ```bash
   cp config/config.example.yaml config/config.yaml
   cp config/samples.example.tsv config/samples.tsv
   ```

2. Replace placeholder paths and sample identifiers. Keep paths to restricted data outside the repository.
3. Perform a dry run:

   ```bash
   snakemake --snakefile workflow/Snakefile --configfile config/config.yaml --dry-run
   ```

4. Run locally with Conda environments:

   ```bash
   snakemake --snakefile workflow/Snakefile --configfile config/config.yaml \
     --use-conda --cores 8 --rerun-incomplete --printshellcmds
   ```

For a cluster deployment, adapt the SLURM profile under `profiles/slurm/` to the server's scheduler and module policy.

## Data policy

Do not commit FASTQ, SAM/BAM/CRAM, VCF/BCF, BEAGLE, reference-genome files, sample metadata, credentials, checksums tied to private filenames, or analysis results. Before each push, follow [docs/privacy-and-release-checklist.md](docs/privacy-and-release-checklist.md).

## Workflow provenance

The workflow design follows the doctoral research methodology and builds on modified GRENEPIPE and LOCO-PIPE concepts. External workflows and software must be cited and licensed according to their upstream projects when their code is imported. This repository should describe precisely which parts are original, adapted, or called as external dependencies.

## Status

This is an initial, data-free scaffold. Server-side scripts still need to be inventoried, sanitized, mapped to workflow stages, and tested on synthetic or openly shareable miniature inputs.
