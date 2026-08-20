# Replicated BayPass candidate SNPs and loci

This document records the corrected, SNP-centred follow-up of the BayPass C2
ecotype contrast. It was designed to address a specific interpretive problem:
dense candidate regions contain both ecotype-associated signal and local
environmental or demographic noise, while a strict region-size cutoff can miss
small but highly repeatable signals.

## Coordinate correction

`baypass_8pops.map` has a header. A historical post-processing read used it as
if it had no header, associating each BayPass marker number with the preceding
genomic position. This did **not** change the BayPass model, C2 statistics or
POD thresholds. It did change every coordinate-derived result.

The corrected reconstruction produced:

- 3,923 markers above the 99.99% empirical POD threshold;
- 50 clusters with at least 15 markers;
- 49 clusters with more than 15 markers;
- eight clusters with at least 50 markers.

Membership of the eight largest clusters was unchanged. Their corrected labels
and coordinates are:

| Label | Chromosome | Start | End | Markers |
|---|---:|---:|---:|---:|
| cl088 | 3 | 62,840,390 | 63,298,550 | 150 |
| cl101 | 4 | 21,290,059 | 22,133,280 | 123 |
| cl110 | 4 | 24,309,142 | 24,927,446 | 117 |
| cl293 | 12 | 49,420,553 | 49,911,172 | 113 |
| cl420 | 15 | 21,013,275 | 21,114,741 | 59 |
| cl470 | 16 | 32,698,155 | 32,815,283 | 54 |
| cl554 / chr18-ECR | 18 | 36,496,390 | 36,519,102 | 65 |
| cl594 | 19 | 38,840,414 | 39,071,570 | 70 |

The old labels must not be mixed with corrected result tables. The display name
`chr18-ECR` is used for corrected cluster `cl554`.

## From all candidates to a stringent working set

For every corrected marker, population-specific allele frequencies were joined
across Bled, Bohinj, Sweden and Switzerland. Within each system:

```text
delta p = p(lake) - p(stream)
```

The sign records which ecotype has the higher frequency of the encoded allele.
`min_abs_delta` is the smallest absolute difference across the four systems and
therefore prevents one extreme comparison from dominating the ranking.

```text
3,923 strict-POD BayPass markers
  -> 3,624 pass complete eight-population QC80
  -> 1,048 have the same delta-p direction in all four pairs
  ->   419 also have min |delta p| >= 0.10
  ->   143 also have min |delta p| >= 0.25
```

```mermaid
flowchart LR
    A[3,923 strict-POD markers] --> B[3,624 complete QC80]
    B --> C[1,048 same direction in 4/4 pairs]
    C --> D[419 min abs delta p >= 0.10]
    D --> E[143 min abs delta p >= 0.25]
    E --> F[106 markers in six priority loci]
    E --> G[37 markers in other loci]
    F --> H[Depth and allele-balance checks]
    E --> I[Gene overlap and nearest-gene annotation]
```

No marker had `min |delta p| >= 0.50`. The data therefore support strongly and
repeatedly frequency-shifted markers, not a universally fixed diagnostic allele
with FST equal to one.

The stringent 143-SNP set is a prioritisation set. It is not an independent
significance test because BayPass, delta-p and site-wise FST are derived from
the same sequencing data.

## What the original region strata capture

| Stratum | QC SNPs | Same direction 4/4 | Min abs(delta p) >= 0.25 |
|---|---:|---:|---:|
| All corrected candidates | 3,624 | 1,048 (28.9%) | 143 |
| Historical 49-region stratum (`n > 15`) | 1,631 | 468 (28.7%) | 82 |
| Eight largest regions (`n >= 50`) | 738 | 291 (39.4%) | 65 |

The eight largest regions are enriched for highly repeatable SNPs, but 61 of
143 stringent candidates lie outside the 49-region stratum. Region thresholds
are therefore useful summaries, not biological boundaries.

## Six prioritised multi-marker loci

Six loci contained at least four stringent SNPs and together accounted for 106
of the 143 candidates (74.1%). The four-SNP rule is an exploratory follow-up
criterion rather than a statistical cutoff.

| Locus | BayPass markers | QC markers | Direction 4/4 | Min abs(delta p) >= 0.25 | Largest min abs(delta p) |
|---|---:|---:|---:|---:|---:|
| chr18-ECR | 65 | 65 | 65 | 64 | 0.378 |
| cl386 | 14 | 14 | 14 | 14 | 0.336 |
| cl543 | 17 | 17 | 13 | 13 | 0.439 |
| cl238 | 15 | 13 | 13 | 7 | 0.339 |
| cl1008 | 11 | 11 | 11 | 4 | 0.338 |
| cl557 | 5 | 5 | 5 | 4 | 0.274 |

This ranking separates two kinds of evidence:

- chr18-ECR is the largest and most internally coherent block;
- cl543 contains the strongest individual replicated SNPs;
- cl386 is a compact 14-of-14 signal that the historical `n > 15` filter
  excluded by one marker.

![Integrated chr18-ECR result](images/candidate-validation/chr18-ecr-integrated.png)

## Sequencing-depth and allele-orientation checks

Raw read counts and normalized regional depth were evaluated for the priority
loci across 112 individuals.

- none of 560 individual-by-locus observations failed the broad regional depth
  QC rule;
- none of 56 newly tested candidate SNPs failed site-depth QC;
- intermediate block-like classes had pooled reference fractions compatible
  with 0.5 at every locus;
- lake-enriched alleles were non-reference at every tested SNP in cl238, cl386,
  cl543 and cl557, mixed in cl1008, and reference at every chr18-ECR marker.

The reversal of reference orientation between chr18-ECR and four other loci is
important: one systematic reference-mapping bias cannot generate both patterns.

Only cl557 in the Bled pair retained an ecotype depth difference after BH
correction (median target/flank ratio 0.777 in lake fish and 0.985 in stream
fish; q = 0.016). The depth-score correlation was Bled-specific and disappeared
after adjustment for population pair and ecotype. cl557 remains a secondary
candidate with an explicit depth caveat rather than being excluded.

![Allele-score distributions](images/candidate-validation/priority-loci-allele-score.png)

![Normalized depth](images/candidate-validation/priority-loci-normalized-depth.png)

![Depth by block-like allele class](images/candidate-validation/priority-loci-depth-by-score.png)

The categories `lake-associated-like`, `intermediate` and
`stream-associated-like` are descriptive aggregate read-count classes. They do
not represent formally phased haplotypes.

## Gene-level interpretation

Gene-level BioMart annotation of the 36 stringent loci contained 83 unique
brown-trout genes. Of the 143 stringent SNPs:

- 26 directly overlapped an annotated gene;
- 92 had a nearest gene within 50 kb;
- 25 had no annotated gene within 50 kb.

The leading direct multi-SNP gene overlaps were:

| Trout gene | Human orthologue | Direct stringent SNPs | Locus |
|---|---|---:|---|
| kcnma1a | KCNMA1 | 4 | cl557 |
| tnmd | TNMD | 3 | cl312 |
| ECHDC3 | ECHDC3 | 2 | cl1008 |
| rab6ba | RAB6B | 2 | cl681 |
| reep6 | REEP6 | 2 | cl671 |
| crtc3 | CRTC3 | 2 | cl798 |

The strongest regional candidates are mostly intergenic:

- all 64 stringent chr18-ECR SNPs are outside annotated genes; NKX1-2 and
  FAM53B are flanking positional candidates only;
- the 13 stringent cl543 SNPs are proximal to several genes but do not overlap
  them directly;
- cl386 has six SNPs within 50 kb of `msx1a` and eight without a gene inside
  50 kb;
- all seven stringent cl238 SNPs lack a gene within 50 kb.

Consequently, “nearest gene” must not be translated into “target gene”. These
signals may be regulatory, linked to an unannotated feature, or mark structural
or haplotypic differentiation. Multiple linked SNPs inside one gene also do not
constitute independent observations.

## Recommended wording

Appropriate:

> replicated candidate ecotype-associated markers and multi-marker candidate
> loci

Avoid:

- confirmed causal alleles;
- diagnostic ecotype loci;
- independent validation;
- formally phased haplotypes;
- assigning an intergenic region to its nearest gene without qualification.

The analysis prioritises reproducible associations with the lake-stream
contrast. It cannot distinguish phenotype formation from other environmental
differences that recur between lake and stream habitats, and it does not replace
a dedicated GWAS or experimental validation.

## Reproduction order

Run the scripts from the repository root. `BASE` is the private BayPass analysis
directory, `PAIR_ROOT` contains the pairwise loco-pipe runs, and
`REFERENCE_FASTA` is the renamed fSalTru1.1 FASTA used by the validation BAMs.

```bash
Rscript scripts/candidate_validation/repair_baypass_marker_coordinates.R BASE
Rscript scripts/candidate_validation/audit_corrected_baypass_regions.R BASE
bash scripts/candidate_validation/extract_all_baypass_candidate_snps.sh BASE PAIR_ROOT
Rscript scripts/candidate_validation/build_all_baypass_candidate_snp_table.R BASE
Rscript scripts/candidate_validation/summarize_replicated_candidate_loci.R BASE
Rscript scripts/candidate_validation/prepare_candidate_loci_followup.R BASE
bash scripts/candidate_validation/extract_priority_loci_validation.sh BASE REFERENCE_FASTA
Rscript scripts/candidate_validation/analyze_priority_loci_validation.R BASE
Rscript scripts/candidate_validation/analyze_priority_loci_depth_score_link.R BASE
```

The chr18-ECR block uses the analogous dedicated extraction and analysis
scripts listed in
[`scripts/candidate_validation/README.md`](../scripts/candidate_validation/README.md).
