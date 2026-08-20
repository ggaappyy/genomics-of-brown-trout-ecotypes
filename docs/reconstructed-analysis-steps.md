# Reconstructed analysis steps

This document records the glue steps reconstructed from the dissertation, the
author's server work diary, retained scripts, and analysis-related ChatGPT/Codex
conversations. The dissertation is authoritative whenever an exploratory note
or conversation contains an older value.

No raw reads, genotype likelihoods, allele-count matrices, individual metadata,
BioMart result tables, or absolute server paths are distributed.

## PCAngsd selection and concordance

The final analysis comprised four comparisons (`bld`, `boh`, `swe`, `swz`).
PCAngsd used MAF 0.05, ten eigenvectors, ten selection eigenvectors, 1,000
iterations, `--selection`, `--pcadapt` and SNP weights. Apply the PCAngsd
retained-sites mask to coordinates from the matching ANGSD MAF file before
interpreting selection rows.

```bash
Rscript scripts/map_pcangsd_selection.R pair.mafs.gz pair.pcangsd.sites \
  pair.pcangsd.out.selection pair.selection.mapped.tsv
Rscript scripts/combine_pcangsd_pairs.R common.mapped.tsv \
  bld bld.selection.mapped.tsv boh boh.selection.mapped.tsv \
  swe swe.selection.mapped.tsv swz swz.selection.mapped.tsv
Rscript scripts/pcangsd_fisher_concordance.R \
  common.mapped.tsv common.fisher 0.001 0.1
```

Validation targets from the dissertation are 1,836 SNPs in the top 0.1% Fisher
tail and 57 of these with `p < 0.1` in every comparison. These values are not
hard-coded. Older notes reporting three comparisons, 2,035 SNPs, or 11
three-way candidates describe an exploratory analysis.

## BayPass repeated runs and POD

The final POD used 50,000 SNPs, covariance and beta parameters from real run 2,
and the same ecotype contrast as the real C2 analysis. Its 99.9% and 99.99% C2
quantiles were used as empirical thresholds. Older 10,000-SNP and 99% examples
in the diary are exploratory.

```bash
Rscript scripts/compare_baypass_runs.R baypass_runs POD_THRESHOLD \
  c2_run1_summary_contrast.out c2_run2_summary_contrast.out \
  c2_run3_summary_contrast.out
```

The dissertation reports run 2 for main visualisations. This comparison records
correlations and a two-of-three consensus without replacing the run-2 result.

## PCAngsd-BayPass overlap

Join the PCAngsd top 0.1% table to BayPass 99.9% POD hits by chromosome and
position and calculate `combined_score = fisher_score + baypass_score`.
`scripts/plotting/rank_shared_snps.R` retains the original join and ranking.

```bash
Rscript scripts/merge_shared_regions.R shared_ranked_snps_0p1pct_999.tsv \
  shared_regions_100kb.tsv 100000 shared_ranked_with_region.tsv
```

The historical workflow reported 28 shared SNPs and 26 regions. Because a later
audit found a one-row marker-coordinate shift in the BayPass post-processing,
these values are retained as historical provenance. A new cross-method
intersection must be regenerated from the corrected BayPass hit table before it
is treated as a result. The Notion result with 11 intersecting 100-kb windows
belongs to an older window-based analysis.

## OHANA model choice

Thinned BEAGLE data were converted with `convert bgl2lgm`; `qpas` was evaluated
for K=2 through K=8 using `-mi 50`. The dissertation's pairwise BIC table reports
K=2 through K=4. Record the final qpas log-likelihood in a TSV with columns
`pair`, `K`, `LL`, `n_snps`, and `n_individuals`, then run:

```bash
Rscript scripts/ohana_bic.R ohana_models.tsv ohana_bic.tsv
```

The dissertation formula is `BIC = -2*LL + N*(K-1)*log(n_SNP)`. The exact log
parser was not retained, so the repository does not guess qpas log formatting.

## BioMart and g:Profiler

```bash
Rscript scripts/prepare_biomart_regions.R candidates.tsv candidates.biomart.txt 0
Rscript scripts/prepare_biomart_regions.R candidates.tsv candidates.500bp.biomart.txt 500
```

The downstream steps were manual: Ensembl BioMart used the brown trout 1.1 gene
annotation and exported unique gene/orthologue annotations; g:Profiler was used
for functional profiling. Because dated web queries were not retained in a
machine-readable form, this repository documents rather than fabricates them.

## Conversation-derived plotting provenance

Later conversations produced Slovenian labels, vertical population names,
two-row chromosome displays, shared legends, gene tracks and eight zoom panels.
Those presentation choices remain in `scripts/plotting/` and do not alter
candidate selection. Some chats explored alternative genes or older BioMart
exports; only the sets reported in the dissertation belong to final inference.

