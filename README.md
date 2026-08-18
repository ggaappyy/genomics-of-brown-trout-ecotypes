# Genomics of brown trout ecotypes

Reproducible computational workflow for a low-coverage whole-genome sequencing (lcWGS) study of lake and stream ecotypes of brown trout (*Salmo trutta*).

This repository contains analysis configurations, original downstream scripts, and methodological documentation. Raw reads, alignments, genotype-likelihood files, sample-level metadata, and analysis results are not distributed here.

## Workflow overview

```text
Paired-end FASTQ
  -> grenepipe: read QC, alignment, duplicate marking and BAM processing
  -> loco-pipe: genotype likelihoods and population-genomic analyses
  -> custom analyses: PCAngsd selection, BayPass, candidate regions and plotting
```

The upstream workflows are referenced rather than copied into this repository.

## Upstream workflows and exact versions

### 1. Read processing with grenepipe

[grenepipe](https://github.com/moiexpositoalonsolab/grenepipe) was used at:

- version: `v0.15.0`
- commit: [`53912b0749f90c7c29ecde2855657318e1269020`](https://github.com/moiexpositoalonsolab/grenepipe/tree/53912b0749f90c7c29ecde2855657318e1269020)
- study configuration: [`config/grenepipe.v0.15.0.yaml`](config/grenepipe.v0.15.0.yaml)

The published configuration is the configuration used for the analysis, with private absolute paths replaced by explicit placeholders. The private sample sheet and FASTQ paths are not included.

### 2. Population genomics with loco-pipe

[loco-pipe](https://github.com/sudmantlab/loco-pipe) was used at:

- nearest tag and revision: `v0.1.0-62-gfcef965`
- commit: [`fcef965951f29afd7f4420312d7dc88f706b6f12`](https://github.com/sudmantlab/loco-pipe/tree/fcef965951f29afd7f4420312d7dc88f706b6f12)

loco-pipe was run five times:

| Run scope | Ecotype comparison | Published configuration |
|---|---|---|
| All samples | Four lake-stream population pairs together | [`loco-pipe.all-populations.yaml`](config/loco-pipe.all-populations.yaml) |
| Population pair | Bohinj lake vs Ribnica stream | [`loco-pipe.population-pair.yaml`](config/loco-pipe.population-pair.yaml) |
| Population pair | Swedish lake vs stream populations | [`loco-pipe.population-pair.yaml`](config/loco-pipe.population-pair.yaml) |
| Population pair | Swiss lake vs stream populations | [`loco-pipe.population-pair.yaml`](config/loco-pipe.population-pair.yaml) |
| Population pair | Bled lake vs stream populations | [`loco-pipe.bled-pair.yaml`](config/loco-pipe.bled-pair.yaml) |

The Bohinj/Ribnica, Swedish, and Swiss pairwise runs share one published configuration. The Bled configuration is retained separately to preserve the run-level provenance. Project directories, reference paths, and upstream script paths have been replaced by placeholders; sample tables and BAM lists remain private.

## Main configuration differences

The all-sample run grouped plots by population, whereas pairwise runs grouped samples by ecotype. OHANA was evaluated from `K = 2` to `K = 8`; pairwise BIC comparisons reported in the dissertation cover `K = 2` to `K = 4`.

All population-structure input sets were thinned by retaining every 100th SNP. LOSTRUCT used windows of 100 SNPs, retained three local PCs and six MDS axes, and classified windows with `z > 3` as outliers.

All other settings can be inspected directly in the version-controlled YAML files.

## Custom downstream analyses

Code not supplied by the upstream workflows belongs under [`scripts/`](scripts/). The first curated utilities cover:

- PCAngsd selection-signal aggregation in genomic windows;
- construction of BayPass count, coordinate, and ecotype-contrast files;
- empirical BayPass C2 thresholds from pseudo-observed data.

The original result-producing and plotting scripts are published under [`scripts/plotting/`](scripts/plotting/). They are retained as analysis provenance and may contain original server paths, fixed input/output names, population labels, manual thresholds, and exploratory code. They are not a turnkey workflow: users should inspect and adapt these settings before running them. Curated command-line utilities are stored directly under [`scripts/`](scripts/).

`scripts/plotting/baypass_utils.R` is intentionally not included because it is distributed with BayPass rather than authored in this study. Obtain the matching utility file from the BayPass 3.1 distribution when reproducing POD simulation.

The reconstructed final BayPass 3.1 analysis used the full common panel of approximately 25.15 million SNPs across eight populations, followed by C2 testing and a 50,000-SNP pseudo-observed-data calibration. See [`docs/baypass-workflow.md`](docs/baypass-workflow.md).

PCAngsd selection, the three-run BayPass analysis, historical candidate-region
rules, and functional annotation are summarized in
[`docs/selection-workflow.md`](docs/selection-workflow.md). The corrected
coordinate reconstruction and SNP-centred validation are documented separately
in [`docs/candidate-snp-validation.md`](docs/candidate-snp-validation.md).

The reconstructed commands linking these stages, together with warnings about
older exploratory variants recovered from the work diary and analysis chats,
are recorded in [`docs/reconstructed-analysis-steps.md`](docs/reconstructed-analysis-steps.md).

## Example outputs

The following publication-style examples are reproduced from the dissertation.
They illustrate the expected outputs without distributing genomic data or
sample-level metadata.

### Parallel selection signal across four systems

![PCAngsd Fisher-combined Manhattan plot](docs/images/pcangsd-fisher-manhattan.png)

The upper 0.1% of the Fisher-combined PCAngsd distribution contained 1,836 SNPs
shared across the four population-pair analyses.

### Eight strongest BayPass candidate regions

![Zoomed BayPass candidate regions with BioMart gene tracks](docs/images/baypass-eight-candidate-regions.png)

Regional C2 signals are shown together with POD thresholds and BioMart gene
tracks for the eight corrected regions containing at least 50 strongly
supported SNPs.

<p align="center">
  <img src="docs/images/pcangsd-baypass-overlap.png" alt="Overlap between BayPass and PCAngsd candidate SNPs" width="48%">
  <img src="docs/images/pcangsd-concordance.png" alt="PCAngsd concordance among four systems" width="48%">
</p>

The displayed 28-SNP method intersection is a historical output generated
before the BayPass coordinate correction. It is retained as provenance and
must be regenerated from corrected coordinates before biological reuse. Within
the PCAngsd Fisher tail, 57 SNPs passed the concordance criterion in all four
systems.

### Replicated candidate SNPs and multi-marker loci

The corrected strict-POD set contains 3,923 BayPass markers. After complete
eight-population QC, 1,048 markers showed the same signed lake-stream
frequency shift in all four systems, and 143 retained a minimum absolute
frequency difference of 0.25. Six exploratory multi-marker loci contained 106
of those 143 stringent markers.

![Allele-score distributions at five additional priority loci](docs/images/candidate-validation/priority-loci-allele-score.png)

See the [candidate-SNP validation report](docs/candidate-snp-validation.md) for
the full filtering logic, depth and allele-balance checks, gene annotation, and
interpretive limitations.

## Reference genome

Reads were aligned to the *Salmo trutta* fSalTru1.2 reference assembly (`GCA_901001165.2`). Functional annotation of candidate loci was subsequently performed against the *Salmo trutta* 1.1 annotation in BioMart, as reported in the dissertation. Reference sequences are not stored in this repository.

## Repository layout

```text
config/           Sanitized configurations used with grenepipe and loco-pipe
docs/             Analysis methods and workflow documentation
scripts/          Curated utilities and original plotting scripts
  candidate_validation/  Corrected BayPass SNP/locus follow-up workflow
environment.yaml Dependencies for the custom scripts
```

## Reproduction

1. Obtain the reference assembly and private sequencing data through the appropriate route.
2. Check out the exact grenepipe commit and replace only the placeholder paths in `config/grenepipe.v0.15.0.yaml`.
3. Run grenepipe following its upstream documentation to produce processed BAM files.
4. Check out the exact loco-pipe commit and choose the configuration matching the intended analysis scope.
5. Create private sample tables and BAM lists using the schemas documented by the upstream workflows.
6. Run the custom scripts only after inspecting their command-line usage and assumptions.

## Data and privacy policy

Raw or processed genomic data, private sample sheets, BAM lists, reference files, credentials, and generated results are not distributed. Some original plotting scripts retain historical server paths solely to document how the analyses were run; those paths do not provide access to the underlying data.

## Status

The upstream workflow versions, sanitized configurations, corrected BayPass
coordinates, candidate-SNP follow-up, curated downstream utilities, and
original plotting scripts are documented.
