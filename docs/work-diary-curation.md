# Work-diary curation

This repository does not contain the original Notion export. The export is a private research diary with server paths, usernames, terminal transcripts, intermediate results, exploratory analyses, screenshots, and duplicated commands. Copying it verbatim would make the workflow harder to understand and could expose infrastructure details.

## Curation principles

Material is included only when it is:

- part of the final or clearly retained analysis strategy;
- reproducible from declared inputs and parameters;
- independent of a specific server directory layout;
- free of sample-level data and credentials;
- attributable and compatible with upstream licenses;
- expressed as a script, workflow rule, environment, or concise methods document.

Exact server paths, usernames, shell prompts, ad-hoc file repairs, copied software-installation tutorials, interactive debugging, figures containing results, and generated tables are excluded.

## Included or promoted

| Diary topic | Repository representation | Status |
|---|---|---|
| GRENEPIPE read QC and mapping | Exact upstream commit and sanitized study configuration | Documented |
| Reference fSalTru1.1 | Configurable FASTA path; sequence file excluded | Documented |
| ANGSD genotype likelihoods and SNP filters | Exact loco-pipe commit and three distinct sanitized configurations | Documented |
| Site-frequency spectra and FST | loco-pipe configurations and analysis plan | Documented |
| PCAngsd selection scans | Parameterized post-processing scripts | Initial reusable scripts |
| Window aggregation of selection evidence | `scripts/pcangsd_window_scan.R` | Curated |
| BayPass count-matrix preparation | `scripts/prepare_baypass_counts.R` | Curated with explicit assumptions |
| BayPass POD calibration | `scripts/baypass_pod_thresholds.R` | Curated post-processing |
| Ohana ancestry modelling | Exact loco-pipe configurations | Documented |
| lostruct local PCA | Exact configurations, including distinct Bled settings | Documented |
| PCAngsd/BayPass intersection | Analysis plan | Pending consistent coordinate and threshold schema |
| Functional annotation and GO enrichment | Analysis plan | Web/database provenance must be recorded |

## Deferred exploratory material

STITCH, BEAGLE imputation, GWAS, BayeScan, NGSRelate, NeEstimator, and ngsLD notes are retained privately but are not part of the core dissertation pipeline represented here. They should be added only if the final thesis methods or a separate reproducibility objective requires them.

## Parameter discrepancies to resolve

The diary records multiple exploratory settings. Examples include MAPQ thresholds of 20 and 30, different minimum-individual depths, dataset-specific total-depth limits, 50-kb and 100-kb selection windows, and several top-percent cutoffs. These are not interchangeable.

Before activating a downstream rule:

1. identify the exact final input dataset;
2. derive total-depth limits from its empirical depth distribution;
3. confirm the final thesis parameter in the methods and result-producing command;
4. record the value in configuration rather than source code;
5. retain a provenance record linking the output to the configuration and software version.

## Next migration batch

The upstream workflow configurations are now preserved. The next curation target is the set of original result-producing R scripts for PCAngsd, BayPass, candidate-region intersections, diversity contrasts, and publication figures. Each script must be changed from hard-coded server paths to command-line inputs before publication.
