"""Run the published workflow or search a compatible assembly collection."""

import argparse
from importlib.util import find_spec
import json
from pathlib import Path
import shutil
import subprocess
import sys

from common import ROOT, profiling_cohort, require, sha256


SCRIPTS = Path(__file__).resolve().parent
SNAPSHOT = ROOT / 'data/04_bgc_profiling'
STAGES = dict(enumerate(('Select candidate MAGs', 'Verify MAG provenance',
                         'Build the field-sample cohort', 'Verify frozen profiling inputs',
                         'Map short reads', 'Report short-read detection',
                         'Search and report nucleotide matches in assemblies',
                         'Search cyclase HMM profiles and evaluate gene neighborhoods',
                         'Compare focal microbiomes with their habitat background'), start=1))


def python_stage(script, *args):
    subprocess.run([sys.executable, SCRIPTS / script, *map(str, args)], check=True)


def check_snapshot():
    manifest = json.loads((SNAPSHOT / 'manifest.json').read_text())
    for name, expected in manifest['files'].items():
        path = SNAPSHOT / name
        require(path.is_file(), f'Missing {path}. Restore the tracked profiling snapshot.')
        require(sha256(path) == expected, f'Snapshot checksum mismatch: {path}')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
                                     epilog='\n'.join(f'{stage}  {name}' for stage, name in STAGES.items()))
    parser.add_argument('--from-stage', type=int, choices=STAGES, default=1, help='First stage to run')
    parser.add_argument('--through', type=int, choices=STAGES, help='Last stage (default 3, or --from-stage if later)')
    parser.add_argument('--work-dir', type=Path, default=ROOT / '.local', help='Parent of analysis caches')
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'results', help='Parent of result directories')
    parser.add_argument('--jobs', type=int, default=1, help='Concurrent short-read runs or HMM assembly workers')
    parser.add_argument('--threads', type=int, default=2, help='Tool threads per run or assembly')
    parser.add_argument('--sample', action='append', help='Restrict an analysis branch to selected field sample(s)')
    parser.add_argument('--partial', action='store_true', help='Allow an incomplete short-read report at stage 6')
    parser.add_argument('--scratch-budget-gib', type=int, help='Short-read staging cap')
    parser.add_argument('--min-free-gib', type=int, default=0, help='Preserve this much filesystem free space')
    parser.add_argument('--assemblies', type=Path, help='Stages 7–8 TSV of local assemblies (see README)')
    parser.add_argument('--references', type=Path, help='Stage 7 directory with reference FASTA and gene TSV')
    parser.add_argument('--nucleotide-measurements', type=Path, help='Stage 7 measurements.tsv for comparison in stage 8')
    args = parser.parse_args()
    last = args.through if args.through is not None else max(3, args.from_stage)
    first = args.from_stage
    if first > last:
        parser.error('--through must be at or after --from-stage')
    stages = range(first, last + 1)
    if args.assemblies and first < 7:
        parser.error('Custom assemblies require --from-stage 7 or 8')
    if args.references and first != 7:
        parser.error('Custom nucleotide references require --from-stage 7')
    if args.nucleotide_measurements and 8 not in stages:
        parser.error('--nucleotide-measurements requires stage 8')
    if args.assemblies or args.references:
        if args.work_dir.resolve() == ROOT / '.local' or args.output_dir.resolve() == ROOT / 'results':
            parser.error('Use a separate --work-dir and --output-dir with custom inputs')
    if args.sample and (not any(step in stages for step in (5, 7, 8)) or (5 in stages and last >= 7)):
        parser.error('--sample requires selecting one analysis branch')
    if args.sample and first <= 5 < last and not args.partial:
        parser.error('Use --partial to report a subset of short-read samples')
    if 9 in stages and (args.sample or args.partial or args.assemblies or args.references):
        parser.error('Stage 9 uses the complete published profiling cohort.')
    if args.jobs < 1 or args.threads < 1 or args.min_free_gib < 0:
        parser.error('Jobs and threads must be positive and free-space reserve nonnegative')
    if args.scratch_budget_gib is not None and args.scratch_budget_gib < 1:
        parser.error('--scratch-budget-gib must be positive')

    tools = set()
    if 5 in stages:
        tools.update(('fastp', 'bowtie2', 'bowtie2-build', 'samtools', 'curl'))
    if any(step in stages for step in (6, 7, 9)):
        tools.add('Rscript')
    if 7 in stages:
        tools.update(('blastn', 'makeblastdb', 'gzip'))
        if not args.assemblies:
            tools.add('curl')
    if 8 in stages:
        tools.update(('prodigal', 'hmmsearch', 'blastp', 'gzip'))
        require(find_spec('Bio') is not None, 'Stage 8 requires Biopython. See README.md.')
    missing = sorted(tool for tool in tools if not shutil.which(tool))
    require(not missing, f'Missing tools: {", ".join(missing)}. See README.md.')
    if any(step in stages for step in (4, 5, 6, 9)) or (7 in stages and not args.references):
        check_snapshot()
    if 'Rscript' in tools:
        subprocess.run(['Rscript', '-e', 'stopifnot(requireNamespace("ggplot2", quietly=TRUE))'], check=True)

    reads_work = args.work_dir / 'profiling'
    reads_out = args.output_dir / 'bgc_profiling'
    fields = args.sample or []
    selected = [argument for field in fields for argument in ('--sample', field)]
    if 5 in stages:
        cohort, _ = profiling_cohort()
        require(set(fields) <= cohort.keys(), 'Selected sample is outside the short-read profiling cohort')
        read_selection = [argument for field in fields or cohort for argument in ('--sample', field)]
    for stage in stages:
        print(f'[{stage}] {STAGES[stage]}', flush=True)
        if stage in (1, 2, 3):
            script = ('01_candidates.py', '02_verified_mags.py', '03_cohort_selection.py')[stage - 1]
            python_stage(script)
        elif stage == 5:
            budget = ['--scratch-budget-gib', args.scratch_budget_gib] if args.scratch_budget_gib else []
            python_stage('05_profile_reads.py', '--work-dir', reads_work, '--jobs', args.jobs,
                         '--threads', args.threads, '--min-free-gib', args.min_free_gib, *budget, *read_selection)
        elif stage == 6:
            python_stage('06_summarize_profiles.py', '--work-dir', reads_work, '--output-dir', reads_out,
                         *(['--partial'] if args.partial else []))
            actual = reads_out / 'partial' if args.partial else reads_out
            subprocess.run(['Rscript', SCRIPTS / 'plot_prevalence.R', actual], check=True)
        elif stage == 7:
            paths = [item for flag, path in (('--assemblies', args.assemblies), ('--references', args.references))
                     if path is not None for item in (flag, path)]
            python_stage('07_search_contigs.py', '--work-dir', args.work_dir / 'contig_search',
                         '--output-dir', args.output_dir / 'contig_search', '--threads', args.threads,
                         '--min-free-gib', args.min_free_gib, *paths, *selected)
        elif stage == 8:
            comparison = args.nucleotide_measurements or args.output_dir / 'contig_search' / 'measurements.tsv'
            options = (['--nucleotide-measurements', comparison]
                       if args.nucleotide_measurements or (comparison.is_file() and not args.assemblies) else [])
            assemblies = ['--assemblies', args.assemblies] if args.assemblies else []
            python_stage('08_search_hmm.py', '--work-dir', args.work_dir / 'hmm_search',
                         '--output-dir', args.output_dir / 'hmm_search', '--jobs', args.jobs,
                         '--threads', args.threads, '--min-free-gib', args.min_free_gib,
                         *options, *assemblies, *selected)
        elif stage == 9:
            profiling = (reads_out if 6 in stages or (reads_out / 'methods.json').is_file()
                         else ROOT / 'results/bgc_profiling')
            python_stage('09_compare_communities.py', '--profiling-dir', profiling,
                         '--work-dir', args.work_dir / 'community_comparison',
                         '--output-dir', args.output_dir / 'community_comparison')


if __name__ == '__main__':
    try:
        main()
    except subprocess.CalledProcessError as error:
        raise SystemExit(error.returncode) from None
