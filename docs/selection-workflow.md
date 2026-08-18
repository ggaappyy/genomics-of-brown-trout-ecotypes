# Selection scans and intersection workflow

This document records the selection analyses described in the dissertation.

## PCAngsd selection scans

Each of the four lake-stream population pairs was analysed separately from genotype likelihoods. The selection analysis used:

```text
minimum MAF:       0.05
eigenvectors:      10 (--eig 10)
maximum iterations: 1000 (--iter 1000)
selection test:    --selection
SNP contribution:  --pcadapt and --snp_weights
```

For each pair, the top 0.1% of SNPs ranked by the LRT selection statistic was retained. Selection p-values for SNPs present in all four pairwise results were combined with Fisher's method. The top 0.1% of the combined distribution contained 1,836 SNPs. Of these, 57 also passed the per-system concordance criterion `p < 0.1` in all four systems.

An exploratory complementary analysis aggregated the selection signal in 50-kb sliding windows. The primary reported candidate-SNP analysis remained SNP based.

## BayPass selection scan

The BayPass analysis used 25,145,915 SNPs across eight populations. The core model estimated the population covariance matrix (Omega) and XtX; the C2 contrast tested the replicated lake-versus-stream effect. Three runs with independent seeds were used to assess robustness. A 50,000-SNP pseudo-observed dataset provided empirical C2 thresholds.

The 99.9% POD threshold identified 34,150 SNPs. After correcting the
header-aware marker-to-map join, the stricter 99.99% threshold contained 3,923
mapped SNPs. SNPs exceeding the stricter threshold were clustered when
separated by less than 100 kb. There are 50 clusters with at least 15 markers
and 49 clusters with **more than** 15 markers; the latter rule defines the
historical 49-region set. The eight regions containing at least 50 supported
SNPs were selected for detailed regional plots. See
[`candidate-snp-validation.md`](candidate-snp-validation.md) for the coordinate
audit and SNP-centred follow-up.

## Intersection

The historical top 0.1% PCAngsd Fisher candidates were intersected with BayPass
SNPs passing the 99.9% POD threshold by chromosome and position. That workflow
reported 28 SNPs and 26 merged regions. Any regenerated cross-method
intersection must use the corrected, header-aware BayPass marker coordinates;
the historical count is retained here as provenance rather than reused as a
validation of the corrected SNP set.

Shared SNPs were ranked by the sum of the PCAngsd Fisher score and the BayPass `-log10(p)` score. This combined score reproduces the ranking used in the dissertation; it should be interpreted as a descriptive prioritisation score rather than as a calibrated probability.

## Functional annotation

Candidate SNPs and regions were converted to genomic intervals and queried in BioMart using the *Salmo trutta* 1.1 annotation. Gene identifiers were evaluated with g:Profiler using brown trout annotations and comparative mappings to rainbow trout (*Oncorhynchus mykiss*), zebrafish (*Danio rerio*), and human orthologues where applicable.

The PCAngsd combined set mapped to 540 genes, while the 57 concordant SNPs were considered separately. The 49 BayPass regions contained 290 brown trout genes, corresponding to 189 distinct human orthologues. The PCAngsd-BayPass overlap mapped to 12 genes associated with 80 Gene Ontology terms.
