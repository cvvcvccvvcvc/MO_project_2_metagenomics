# Data and workflow

The [README](../README.md) lists the environment, inputs, and commands. On Python ≥3.11, `python3 scripts/run.py --through 3` reproduces the cohort selection from pinned sources.

| Stage directory under `data/` | Method | Outputs |
|---|---|---|
| `00_project1_snapshot/` | Original catalogue export from project 1. See `manifest.json` for provenance. The script verifies SHA-256 before selection. | 198 source rows. |
| `01_candidates/` | [01_candidates.py](../scripts/01_candidates.py) keeps records labelled `source_genome_type == MAG` or with an `MGYG…` ID. | `candidates.tsv` contains 17 records for review. `excluded.tsv` records 181 rows outside the discovery filter, with reasons. MAG status is verified in stage 2. |
| `02_verified_mags/` | [02_verified_mags.py](../scripts/02_verified_mags.py) verifies the source snapshots and applies the recorded classifications. | `mags.tsv` contains 8 MAGs. `excluded_isolates.tsv` contains 9 isolates. Both retain the original catalogue columns and append `review_*` columns. |
| `03_cohort_selection/` | [03_cohort_selection.py](../scripts/03_cohort_selection.py) applies study selection decisions, joins the authors' tables by field sample, and verifies links to sequencing reads. | `selected_mags.tsv` contains 4 MAGs, and `excluded_mags.tsv` records the other 4 with reasons. `seed_reads.tsv` records the source short-read runs, URLs, MD5 checksums, and sizes. |

**The 27 wooded dune samples.** MAG `MGYG000499131` came from field sample `MFD04434`. The source long-read BioProject, PRJEB58634, contains 154 samples, four labelled `Wooded dunes`. The authors' field ID links the same sample to short-read run SRR28023077 in BioProject PRJNA1071982. The published short-read table has 28 soil samples from wooded dunes. Restricting the cohort to subproject P08_1 leaves 27, including MFD04434. All 27 have a taxonomic profile and registered Illumina metagenomic reads. The remaining sample, MFD06237, belongs to P08_5.

The instructor proposed comparing samples within a BioProject. To make the ecological comparison, we also selected by subproject, sample material, habitat, and profile availability. All 353 samples in [samples.tsv](../data/03_cohort_selection/samples.tsv) belong to the short-read BioProject, and 15 also belong to the long-read set. Within the four selected habitats, three samples lacked a profile and were excluded. Each row represents one field sample. The `seed_genome_ids` field identifies the source MAG that led to selecting the habitat. The cohort table sets `bgc_status` to `not_tested` for every sample. Read-based detection calls are recorded in the mapping report.

## Manual review and selection

We traced the primary records and assessed sample provenance during the source audit. The workflow applies those recorded decisions.

- [decisions/02_genome_review.tsv](../decisions/02_genome_review.tsv) records the MAG or isolate classification, resolved accessions, date, rationale, and primary evidence for each candidate. It includes the corrected classification of RSC-3.
- [decisions/03_study_selection.tsv](../decisions/03_study_selection.tsv) records whether each of the eight MAGs was included and why. The choice of Microflora Danica is recorded here.

For new data, run `python3 scripts/run.py --through 1`, review the candidates, and fill in the genome review table. Run with `--through 2` to review the resulting MAGs and record the study selection. The next stage stops on a missing decision, unknown status, or mismatched record list. Both decision tables are complete for the current cohort.

## Source files

The [source registry](../config/sources.tsv) records the stage, purpose, local path, exact URL, retrieval date, and SHA-256 for each external file. The primary BioSample and study records and ENA run tables are in separate subdirectories of `02_verified_mags/sources/`. The Microflora Danica tables and the published profiles archive belong in `03_cohort_selection/sources/`. These files are workflow inputs.

Git includes small API responses so reruns use the same metadata snapshot. The workflow downloads the four author tables pinned to Git revisions and the Zenodo archive when absent. It keeps those downloads outside Git and stops if their SHA-256 checksums differ from the registry. Cohort selection reads the header of one table directly from the profiles archive. Stage 5 downloads FASTQ files.

The catalogue snapshot and decision tables are the inputs needed to reproduce selection. To adopt a new version of a source, update the registry separately and review any affected decisions. See [research.md](research.md) for the selection rationale and analysis.

## Mapping inputs

[data/04_bgc_profiling](../data/04_bgc_profiling) holds four BGC intervals, their gene coordinates and provenance, and a manifest of 706 FASTQ files. Coordinates are zero-based and end-exclusive. The snapshot contains the intervals needed from project 1. The preparation script verifies each interval's hash against the source catalogue. The default run uses the bundled snapshot and is independent of the project 1 checkout.

To reimport from the original gene neighbourhoods or the ENA report, see `python3 scripts/04_prepare_profiling.py --help`. The [manifest](../data/04_bgc_profiling/manifest.json) records the report URL and snapshot checksums.

## Slurm access

ITMO CT uses the gateway `ctlab.itmo.ru` and Slurm controller `sphinx`. Set `ITMO_USER` and `ITMO_SSH_KEY` locally using your authorised access configuration. Keep the login and private key outside the repository.

```bash
ssh -t -i "$ITMO_SSH_KEY" -o IdentitiesOnly=yes "$ITMO_USER@ctlab.itmo.ru" ssh sphinx
```

On `sphinx`, check the queue and submit jobs with `sbatch`. Jobs use compute nodes on the `main` partition with the `normal` QoS.

```bash
squeue -u "$USER"
sinfo -p main -N
sacctmgr -nP show qos normal format=Name,MaxTRESPU,MaxJobsPU,MaxSubmitJobsPU
```

The home directory is `/nfs/home/$USER` and the scratch directory is `/mnt/tank/scratch/$USER`. Keep environments, temporary files, and project results on scratch. Budget **250 GB** across both directories and verify the actual quota before submitting. The `df` command reports free space for the entire volume. Use a short Slurm job to verify that the chosen node can access scratch.

## Mapping and reporting

The local command in the [README](../README.md) runs stages 5–6 through `run.py`. To summarise an existing cache, run `python3 scripts/run.py --from-stage 6`.

The mapping workflow was verified with fastp 1.4.0, Bowtie 2.5.5, and samtools 1.23.1. The figure used R 4.5.2 and ggplot2 4.0.2. See [research.md](research.md#short-reads) for normalisation and detection criteria.

The manifest lists 771 GB of compressed FASTQ files. The workflow keeps pairs for active and incomplete samples on disk. It verifies size and MD5, streams fastp output into Bowtie 2, and removes temporary files after writing the metrics. Repeat the same command to resume from `.local/profiling/runs/`. If you change the configuration, use a different `--work-dir` for both mapping and reporting. Use `--sample <field_sample>` to process one sample.

A complete report requires every sample remaining after the [technical exclusions](../decisions/04_profiling_exclusions.tsv). Excluded samples have a missing BGC status. Use `--partial` to write an interim report to `results/bgc_profiling/partial/`. In the results directory, `measurements.tsv` contains sample-by-BGC metrics, `summary.tsv` contains the 16 plotting rows, `matrix.tsv` contains the 4 × 4 summary, and `methods.json` records input checksums, versions, and parameters. The workflow generates `prevalence.pdf` from the same summary.

### Mapping on Slurm

Compute nodes run the same workflow. Prepare a pinned `env/` environment in the experiment directory on shared scratch. Use Python ≥3.11 with the tool versions above and ggplot2. Save the exact package list alongside the log. From a clean checkout, run:

```bash
revision=$(git rev-parse HEAD)
sbatch --output="$experiment/logs/slurm-%j.out" scripts/profile_reads.sbatch "$experiment" "$revision"
```

Set `experiment` to an absolute path on scratch with a `logs/` directory already in place. The script runs up to eight downloads in parallel and checks the Git revision before starting. The experiment directory holds metrics in `profiling/runs/` and the summary and figure in `results/bgc_profiling/`.

The `profiling/scratch/` budget is 48 GiB. Before starting a sample, the script checks the remaining FASTQ bytes, saved partial files, and 1 GiB for mapping each active sample. It also requires 15 GiB of free filesystem space. Check your personal quota separately because the space check covers the entire filesystem. The workflow frees each completed sample's space after writing its metrics atomically.

After an interrupted download, curl resumes from the saved offset. Each FASTQ allows 12 retries with waits from 30 seconds to 4 hours. An available slot takes the next sample as disk space allows. If a sample exhausts its retries, the script records the error and continues processing the queue. It reports all incomplete samples at the end. Rerunning with the same revision and environment reuses completed metrics and remaining FASTQ files. The Slurm job requests up to four days to accommodate retry delays.

If failed samples repeatedly yield files with incorrect size or MD5 over an unstable HTTPS connection, add `--recover-fastq-http` after the Git revision in the `sbatch` command. [recover_fastq.py](../scripts/recover_fastq.py) retrieves missing FASTQ files from the same ENA server over HTTP. It verifies every byte range and checks the full file's size and MD5 against the original manifest. The regular workflow then resumes using the same cache.

## Search in long-read assemblies

[Stage 7](../scripts/07_search_contigs.py) runs independently of mapping. Its default inputs are the stage 4 BGC snapshot, stage 3 field IDs, pinned metadata from the atlas authors, and the [ENA report](../data/07_contig_search/ena_assemblies.tsv). See the [README input formats](../README.md#search-your-own-assemblies) for using your own FASTA files.

BLAST streams contigs against a small shared reference index. The `contig_search/` work directory retains the parameters, the index, and one JSON file per processed sample. The workflow deletes compressed FASTA files after writing the result and keeps partial downloads for resuming. ENA downloads allow up to 12 retries with waits from 30 seconds to 4 hours. If retries run out for a sample, the workflow finishes the rest and reports the missing sample. Use a new `--work-dir` when changing inputs or BLAST versions.

In `measurements.tsv`, contig coordinates are zero-based and end-exclusive. The status `partial_match` indicates a hit below the recovery criteria. The statuses `no_match` and `unprocessed` indicate an evaluated sample without a match and an assembly that could not be evaluated, respectively. The denominator in `matrix.tsv` and `recovery.pdf` counts only assemblies that were checked.

### Assembly search on Slurm

Create the [environment](../environment.yml) in `$experiment/env` or activate an equivalent environment before submitting. From the root of a clean checkout, run:

```bash
mkdir -p "$experiment/logs"
sbatch --output="$experiment/logs/contig-%j.out" scripts/search_contigs.sbatch \
  "$experiment" "$(git rev-parse HEAD)"
```

Set `experiment` to an absolute path on shared scratch. The job runs `run.py --from-stage 7`, caches work in `assembly-work/contig_search/`, and writes the report to `assembly-results/contig_search/`. Additional arguments go to `run.py`. For example, `--sample MFD04434` checks one source locus. Verify your personal quota before submitting. Override CPU and time settings with `sbatch` options.

## Profile HMM search in assemblies

[Stage 8](../scripts/08_search_hmm.py) uses the stage 7 FASTA inputs and the [pinned profile snapshot](../data/08_hmm_search/manifest.json). It can run independently. The workflow downloads ENA assemblies in verified ranges and checks MD5. Supply local FASTA files using the same manifest as stage 7. Use `--jobs` to set the number of assemblies processed concurrently and `--threads` to set the number of independent Prodigal contig groups and HMMER worker threads per assembly. Temporary FASTA partitions and protein files are removed after use. Completed samples remain cached, and partial reports go to `partial/`. [Independent contigs in Prodigal's metagenomic mode](https://github.com/hyattpd/Prodigal/wiki/Advice-By-Input-Type).

Each row in `cyclases.tsv` records one predicted protein–profile pair. Contig coordinates are zero-based and end-exclusive. The sample summary counts proteins that hit both profiles once. The workflow calculates `additional_vs_nt` when a stage 7 table is available. A match requires at least half the cyclase CDS to overlap a previously recovered locus on the same contig. See the [study design](research.md#hmm-sensitivity-analysis) for the A and C criteria.

On Slurm, prepare the [environment](../environment.yml) in `$experiment/env`. From the root of a clean checkout, run:

```bash
mkdir -p "$experiment/logs"
sbatch --output="$experiment/logs/hmm-%j.out" scripts/search_hmm.sbatch "$experiment" "$(git rev-parse HEAD)"
```

To compare with a separate stage 7 job, add `--nucleotide-measurements /path/to/measurements.tsv`. The cache and results are in `work/hmm_search/` and `results/hmm_search/` inside the experiment directory. Repeat the same command to resume. Budget for 12.13 GB of assemblies, the environment, and temporary protein files when running in parallel.

## Community comparison

`python3 scripts/run.py --from-stage 9` runs [sample selection and genus count extraction](../scripts/09_compare_communities.py), then [dissimilarity calculations and plotting](../scripts/compare_communities.R). It uses the registry's `mfd_profiles` archive and the complete stage 6 report. A standalone run uses `<output-dir>/bgc_profiling/` if it contains `methods.json`, otherwise it uses the archived `results/bgc_profiling/`. If the archive is missing, the script downloads the atlas data. This stage requires Python, R, and ggplot2.

The `community_comparison/` directory contains one row per focal sample in `comparison.tsv`, three pairs in `salt_pairs.tsv`, coordinates for all plotted samples in `pcoa_points.tsv`, the figure in PDF and PNG, and checksums and parameters in `methods.json`. The workflow removes the temporary matrix after analysis. [Study design](research.md#comparison-with-habitat-backgrounds).
