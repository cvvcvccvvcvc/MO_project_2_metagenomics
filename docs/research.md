# Lariocidin-like BGCs in Microflora Danica

The [instructor's assignment](assignment.md) asks us to describe the ecology of samples with candidate biosynthetic gene clusters (BGCs). We used four references from long-read metagenome-assembled genomes (MAGs), one per soil habitat. Their source samples are `MFD04434` (wooded dunes), `MFD04540` (bog woodland), `MFD05442` (Atlantic salt meadows), and `MFD05454` (calcareous grassland). [Reference snapshot](../data/04_bgc_profiling/reference_sources.tsv) · [Cohort selection](workflow.md).

## Short reads

After fastp, we mapped paired-end reads to four nucleotide references with Bowtie 2. A gene passes if reads with MAPQ ≥20 cover at least 50% of its positions. A cluster detection requires genes A and C and more than half of all annotated genes to pass. The 4 × 4 summary reports `n/N (%)` and mean RPKM. The RPKM denominator uses all reads retained by fastp. [Soil BGC mapping method](https://doi.org/10.1128/msystems.01263-23) · [Gene coverage rule](https://doi.org/10.1186/s40168-023-01540-y) · [Summary example](https://doi.org/10.3389/fmicb.2023.1219272).

After [two technical exclusions](../decisions/04_profiling_exclusions.tsv), we screened 351 samples. Two samples gave confident matches to the salt meadow reference, `MFD04733` and `MFD04783` (2/111, 1.8%). In both, reads covered ≥95% of the positions in each of genes A and C. Short-read evidence for each reference in its own source sample was ambiguous. [Summary](../results/bgc_profiling/matrix.tsv) · [Measurements](../results/bgc_profiling/measurements.tsv).

## Search in long-read assemblies

Whole-metagenome assemblies are available for 15 of the 353 samples. The atlas authors selected diverse communities with many unclassified genera, then removed samples with similar community composition or overlapping collection sites. Detection fractions describe this targeted subset. [Selection criteria](https://pmc.ncbi.nlm.nih.gov/articles/PMC12313526/).

A locus counts as recovered if a single BLASTN alignment has ≥90% identity and covers ≥90% of the cluster interval and each annotated gene. This criterion recovered all four clusters in their source samples, with no additional detections in the other 11 assemblies.

## HMM sensitivity analysis

We screened Prodigal-predicted proteins using two profile HMMs for cyclase C. A strong hit requires a score of ≥250 bits and ≥70% model coverage. We searched for a homologous precursor A on the same strand within ±10 kb. For canonical architectures, we also checked for B1 and B2 signals between A and C. Three source loci in the 15 assemblies passed the genomic context checks. In `MFD05442`, Prodigal predicted a 104-amino-acid fragment of the known 443-amino-acid cyclase from the full contig. The full cyclase passed the HMM threshold when screened directly. The search found no additional candidates with genomic context support. [Snapshot and thresholds](../data/08_hmm_search/manifest.json) · [Lasso peptide gene neighbourhoods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5391289/).

## Comparison with habitat backgrounds

We matched six focal samples to published genus profiles by field sample ID. The set includes four source samples verified in assemblies and two additional detections from short reads. Each habitat background contains only samples labelled `not_detected` for that habitat's reference. The backgrounds include 24 samples from wooded dunes, 57 from bog woodland, 101 from salt meadows, and 153 from calcareous grassland. [Genus profiles](https://zenodo.org/records/17162544).

1. Calculate Bray–Curtis dissimilarities on Hellinger-transformed profiles, following the atlas methods. Run a separate principal coordinates analysis (PCoA) for each habitat. Apply the Cailliez correction only to the ordination. [Atlas methods](https://www.nature.com/articles/s41586-025-09794-2) · [Cailliez correction in R](https://search.r-project.org/R/refmans/stats/html/cmdscale.html).
2. For each focal sample, calculate its median dissimilarity to the background samples. Rank it against the median dissimilarity of each background sample to the remaining background. Report the descriptive percentile with half weight for ties, the nearest background sample by geography, and sequencing depth.
3. For the three salt meadow samples, report pairwise community dissimilarities and geographic distances. The two short-read detections were about 280 m apart, and the source sample was about 291 km away. Spatial proximity and targeted selection of source samples limit inference. The comparison describes individual communities. Group tests and associations with pH, moisture, or salinity fall outside its scope. [Group size and heterogeneity of dispersion](https://doi.org/10.1890/12-2010.1).

The comparison used 341 profiles. Among focal samples, `MFD04733` from salt meadows and `MFD05454` from calcareous grassland stood out most from their backgrounds, at the 98th and 94th percentiles. The other salt meadow samples ranked at the 23rd and 27th percentiles. The geographically closest salt meadow pair differed more in community composition than one of the other pairs. The six samples showed no consistent departure from their habitat backgrounds.
