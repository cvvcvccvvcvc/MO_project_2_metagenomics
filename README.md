# Lariocidin-like gene clusters in Microflora Danica metagenomes

We screened soil metagenomes for four candidate lariocidin-like biosynthetic gene clusters (BGCs). We mapped short reads, searched long-read assembly contigs with nucleotide alignments and profile HMMs, and compared the microbial communities of focal samples with their habitat backgrounds. [Study design and limitations](docs/research.md).

## Reproduce the atlas analysis

Create the pinned environment from the root of the cloned repository.

```bash
micromamba create --strict-channel-priority -f environment.yml
micromamba run -n mo-metagenomics python scripts/run.py --help
```

| Stages | Inputs and how to obtain them | Outputs |
|---|---|---|
| 1–3. Select MAGs and samples | Git includes the catalogue snapshot in `data/00_project1_snapshot/` and the decisions in `decisions/`. The scripts download missing inputs from the pinned URLs in the [source registry](config/sources.tsv) and verify SHA-256 checksums. | `data/01_candidates/` through `data/03_cohort_selection/`, including 353 field samples |
| 4–6. Map short reads | Git includes the references, gene coordinates, and [FASTQ manifest](data/04_bgc_profiling/fastq_manifest.tsv). Stage 4 verifies the snapshot. Stage 5 downloads paired FASTQ files from ENA, verifies sizes and MD5 checksums, and frees disk space as it processes samples. The total download is 771 GB. | `results/bgc_profiling/` |
| 7. Search assemblies with nucleotide alignments | Git includes the same references and [15 ENA records](data/07_contig_search/ena_assemblies.tsv). The script links records to field samples, downloads one source FASTA file at a time from ENA, and verifies its size and MD5 checksum. The total download is 12.13 GB. | `results/contig_search/` |
| 8. Search assemblies with profile HMMs | This stage uses the same FASTA files and a [snapshot of models and precursors](data/08_hmm_search/manifest.json) from project 1. The script verifies checksums and downloads assemblies from ENA as needed. | `results/hmm_search/` |
| 9. Compare communities | This stage uses the completed mapping report and published genus counts from a pinned atlas archive. | `results/community_comparison/` |

Run the full workflow with:

```bash
micromamba run -n mo-metagenomics python scripts/run.py --through 9 \
  --scratch-budget-gib 48 --min-free-gib 15
```

By default, `python scripts/run.py` runs stages 1–3. Use `--from-stage 5 --through 6` for mapping and reporting alone. The assembly search can run independently.

```bash
micromamba run -n mo-metagenomics python scripts/run.py --from-stage 7
```

Add `--sample MFD04434` to check one assembly. The partial report goes to `results/contig_search/partial/`. Repeat the same command to resume from the cache in `.local/`. Use `--work-dir` and `--output-dir` for larger runs. See the [Slurm commands](docs/workflow.md#assembly-search-on-slurm) for cluster runs.

The mapping and nucleotide search reports include `measurements.tsv` for each sample–reference pair, `matrix.tsv` for the summary table, `summary.tsv` for the figure data, and `methods.json` for tool versions, parameters, and inputs. Figures are saved alongside the tables.

Mapping and reporting apply the [technical exclusions](decisions/04_profiling_exclusions.tsv). Each habitat denominator counts the samples that were processed.

Run the HMM search on the 15 assemblies with:

```bash
micromamba run -n mo-metagenomics python scripts/run.py --from-stage 8 --jobs 4
```

The optional `--nucleotide-measurements` argument accepts `measurements.tsv` from stage 7 for a coordinate-based comparison. Stage 8 writes `cyclases.tsv`, `samples.tsv`, `habitats.tsv`, and `methods.json`. [Run the HMM search on Slurm](docs/workflow.md#profile-hmm-search-in-assemblies).

You can reproduce the community comparison from the saved mapping report without downloading FASTQ files.

```bash
micromamba run -n mo-metagenomics python scripts/run.py --from-stage 9
```

Outputs include `comparison.tsv`, `salt_pairs.tsv`, and `community_pcoa.pdf`. [Methods and formats](docs/workflow.md#community-comparison).

## Search your own assemblies

Prepare one contig FASTA file per sample. The workflow accepts uncompressed and gzip-compressed files with unique contig IDs within each file. Create a TSV with four columns and resolve relative paths from the TSV's directory.

```tsv
field_sample	habitat	assembly	path
sample01	Meadow	local01	fasta/sample01.fna.gz
sample02	Meadow	local02	fasta/sample02.fna
```

```bash
micromamba run -n mo-metagenomics python scripts/run.py --from-stage 7 \
  --assemblies /path/to/assemblies.tsv --work-dir .local/custom --output-dir .local/custom-results
```

This command searches your assemblies for the four atlas references. Use the same manifest with `--from-stage 8` for the HMM search. To supply your own references for stage 7, add `--references /path/to/references`. Include these files in that directory.

- `references.fna` contains the nucleotide sequences of the BGCs. Use a unique ID as the first word of each FASTA header and omit `|` from IDs.
- `reference_genes.tsv` has the columns `reference`, `role`, `start`, and `end`. Use zero-based, end-exclusive coordinates relative to the BGC sequence. Include the roles `A` and `C` and any other genes in the architecture being tested. Use one row per role per reference.
- Optional `reference_sources.tsv` has the columns `reference`, `field_sample`, and `habitat` to identify a reference's source sample.

[Stage inputs, outputs, and commands](docs/workflow.md) · [Interpretation and limitations](docs/research.md)
