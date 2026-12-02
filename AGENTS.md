# Project 2 · Metagenomics

This project studies the ecology of samples carrying candidate lariocidin-like biosynthetic gene clusters (BGCs). Project 1 is complete. Use the frozen snapshot of its diversity catalogue in this repository. The analysis uses the catalogue without its horizontal gene transfer classifications.

## Choosing a method

Find a primary study with a comparable question, sample material, and unit of observation. In [research.md](docs/research.md), link to its methods and describe which step you are reproducing. Explain any departure and how to verify it. When applying existing thresholds to new clusters, assess sensitivity and specificity across cluster architectures. Treat DNA detection and evidence of antibiotic production as distinct findings. Use an indeterminate status when sequencing depth is insufficient.

## Where to start

| Task | Where to work | Check |
|---|---|---|
| Research question or comparison | [Assignment](docs/assignment.md), [design and references](docs/research.md) | Check the sample population, unit of comparison, and limitations against the primary source |
| Select candidates from the snapshot | [Stage 1](scripts/01_candidates.py), [snapshot manifest](data/00_project1_snapshot/manifest.json) | `python3 scripts/run.py --through 1` |
| Verify MAG provenance | [Stage 2](scripts/02_verified_mags.py), [genome review decisions](decisions/02_genome_review.tsv) | `python3 scripts/run.py --through 2` |
| Select study samples | [Stage 3](scripts/03_cohort_selection.py), [study selection decisions](decisions/03_study_selection.tsv) | `python3 scripts/run.py` |
| Map short reads | [Commands and formats](docs/workflow.md#mapping-and-reporting), [detection rule](docs/research.md#short-reads) | Run one sample and generate a partial report |
| Search contigs | [Stage 7](scripts/07_search_contigs.py), [input formats](README.md#search-your-own-assemblies) | Check one source locus and one fragmented match |
| Search assemblies with HMMs | [Stage 8](scripts/08_search_hmm.py), [profile snapshot](data/08_hmm_search/manifest.json) | Check the source cyclase loci and their neighbouring genes |
| Compare communities | [Stage 9](scripts/09_compare_communities.py), [design](docs/research.md#comparison-with-habitat-backgrounds) | Check six focal samples, three salt meadow pairs, and four panels |

## Data and code

- [run.py](scripts/run.py) is the workflow entry point. When adding a stage, update it, [README.md](README.md), and, where needed, the environment and Slurm scripts in the same change. Document which inputs come with the repository, which must be downloaded or prepared, and where each stage reads and writes its files. Verify the README commands from a clean checkout.
- Use `engineer-change` for code and structure. See [workflow.md](docs/workflow.md) for stage inputs and outputs, and [Slurm access](docs/workflow.md#slurm-access) for login, queue, and quota details.
- Save each new version of the source catalogue as its own snapshot. Register each external file once in the [source registry](config/sources.tsv) with its URL, version or date, and checksum. Preserve stable MAG, field sample, BioSample, run, and BioProject IDs. Use the field sampling design to identify biological replicates.
- Record decisions and their rationale in `decisions/`. Regenerate tables under `data/01_…` through `data/03_…` with the workflow. Preserve parameters, tool versions, and exclusion reasons. Keep large downloads, temporary files, environments, and credentials outside Git.
- Keep each change small and complete. Put selection rules in the relevant stage script and shared I/O in [common.py](scripts/common.py). Stop on a schema, key, or checksum mismatch or an incomplete decision, and identify the affected record. Measure performance on representative data before optimising.
- Run the check for each stage you change. Run the full workflow if you change how stages connect. Explain additions and exclusions when changing the cohort. Update the affected documentation using `agent-project-documentation`, review the diff, and commit only the relevant files in one atomic commit per logical change.
