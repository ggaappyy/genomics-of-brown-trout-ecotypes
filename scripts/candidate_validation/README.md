# Replicated candidate-SNP validation

This directory contains the curated post-BayPass workflow used to correct marker
coordinates, quantify replicated allele-frequency shifts across four
lake-stream pairs, validate the strongest loci against sequencing-depth and
reference-alignment artefacts, and connect stringent SNPs to gene annotations.

The scripts expect the private server directory layout used for the study but
do not embed the private root paths. Supply the BayPass analysis root, the
pairwise loco-pipe root and, where required, the reference FASTA as command-line
arguments. No genomic data, BAM lists, BioMart exports, or sample identifiers
are distributed here.

## Why the coordinate repair is mandatory

The BayPass map contains a header. An earlier post-processing read treated that
header as a marker row, shifting every `MRK` coordinate by one row. BayPass C2
values and POD thresholds were unaffected, but genomic positions, cluster
labels, gene annotations and any coordinate-based intersections required
regeneration. The corrected strict set contains 3,923 markers.

Run these first:

```bash
Rscript scripts/candidate_validation/repair_baypass_marker_coordinates.R BASE
Rscript scripts/candidate_validation/audit_corrected_baypass_regions.R BASE
```

The audit showed that the eight clusters with at least 50 hits retained exactly
the same member SNPs. Their labels and endpoint coordinates changed. There are
50 clusters with at least 15 hits, but 49 with **more than** 15 hits; the latter
is the rule used for the historical “49 regions” label.

## Main SNP workflow

```bash
bash scripts/candidate_validation/extract_all_baypass_candidate_snps.sh BASE PAIR_ROOT
Rscript scripts/candidate_validation/build_all_baypass_candidate_snp_table.R BASE
Rscript scripts/candidate_validation/summarize_replicated_candidate_loci.R BASE
Rscript scripts/candidate_validation/prepare_candidate_loci_followup.R BASE
```

For every strict-POD BayPass marker, the workflow joins the eight
population-specific ANGSD MAF estimates, calculates four signed allele-frequency
differences, and adds site-wise ANGSD/realSFS FST where available.

Definitions:

- `delta_PAIR = p_lake - p_stream` for the same encoded allele;
- `same_direction_4of4` means all four deltas have the same sign;
- `min_abs_delta` is the smallest absolute delta among the four pairs;
- the stringent working set requires `same_direction_4of4` and
  `min_abs_delta >= 0.25`.

The 0.25 cutoff is a descriptive prioritisation rule, not a p-value or a new
BayPass significance threshold. BayPass, delta-p and FST use the same underlying
sequencing data, so this stage is additional characterisation rather than an
independent replication experiment.

## Technical validation

The chr18-ECR locus was checked separately:

```bash
bash scripts/candidate_validation/extract_chr18_ecr_raw_counts.sh BASE REFERENCE_FASTA
Rscript scripts/candidate_validation/analyze_chr18_ecr_raw_balance.R BASE
```

Five additional loci are processed together:

```bash
bash scripts/candidate_validation/extract_priority_loci_validation.sh BASE REFERENCE_FASTA
Rscript scripts/candidate_validation/analyze_priority_loci_validation.R BASE
Rscript scripts/candidate_validation/analyze_priority_loci_depth_score_link.R BASE
```

These scripts compare target depth with equally long flanks, inspect raw
REF/ALT read counts, orient counts to lake- and stream-enriched alleles, and use
three descriptive block-like classes. The classes are not formally phased
haplotypes.

## Gene annotation and VEP preparation

BioMart remains a manual external query. After exporting gene-level brown-trout
and human-orthologue annotations for the generated regions, run:

```bash
Rscript scripts/candidate_validation/annotate_replicated_candidate_snps.R \
  BASE all_36_biomart_human.txt priority_6_biomart_human.txt

Rscript scripts/candidate_validation/prepare_stringent_snps_vep_input.R BASE
```

Gene overlap has stronger positional support than “nearest within 50 kb”. A
nearest gene must not be presented as a causal target without additional
evidence. The VEP input uses fSalTru1.1 coordinates without the locally added
`chr` prefix.

## Supporting and audit utilities

- `extract_corrected_candidate_data.sh` and
  `build_candidate_allele_table.R` reproduce the corrected eight-region table.
- `repair_baypass_marker_coordinates.R` writes corrected hit and cluster tables
  without overwriting the historical outputs.
- `audit_corrected_baypass_regions.R` documents old-to-new cluster membership.

See [`../../docs/candidate-snp-validation.md`](../../docs/candidate-snp-validation.md)
for the result summary, interpretation boundaries and figures.
