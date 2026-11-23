"""Profile the frozen cohort against four BGCs. Resume from completed run records."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
import json
from itertools import islice
from pathlib import Path
import shutil
import subprocess

from common import ROOT, read_table, require, sha256


INPUTS = ROOT / 'data/04_bgc_profiling'
ALIGNMENT = ['--very-sensitive', '--no-unal']
MIN_MAPQ = 20
# Unmapped, secondary and supplementary records are excluded from read counts.
EXCLUDE_FLAGS = 4 | 256 | 2048


def checked_fastq(spec, folder):
    path = folder / f'{spec["run"]}_{spec["mate"]}.fastq.gz'
    if not path.exists():
        temporary = path.with_suffix('.gz.part')
        if not temporary.exists() or temporary.stat().st_size != int(spec['bytes']):
            subprocess.run(
                ['curl', '--fail', '--silent', '--show-error', '--location', '--retry', '3',
                 '--connect-timeout', '20', '--speed-limit', '10240', '--speed-time', '120',
                 '--continue-at', '-', '--output', temporary, spec['url']],
                check=True,
            )
        verify_fastq(temporary, spec)
        temporary.replace(path)
    else:
        verify_fastq(path, spec)
    return path


def verify_fastq(path, spec):
    valid = path.stat().st_size == int(spec['bytes'])
    if valid:
        with path.open('rb') as handle:
            valid = hashlib.file_digest(handle, 'md5').hexdigest() == spec['md5']
    if not valid:
        path.unlink()
        raise ValueError(f'FASTQ checksum/size mismatch for {path.name}: removed the invalid file')


def align(mates, folder, index, threads):
    bam = folder / 'mapped.bam'
    qc = folder / 'fastp.json'
    with (folder / 'fastp.log').open('wb') as qc_log, (folder / 'bowtie2.log').open('wb') as align_log:
        with subprocess.Popen(
            ['fastp', '--thread', str(threads), '--in1', mates[0], '--in2', mates[1],
             '--stdout', '--json', qc, '--html', '/dev/null'],
            stdout=subprocess.PIPE, stderr=qc_log,
        ) as trim:
            with subprocess.Popen(
                ['bowtie2', *ALIGNMENT, '--threads', str(threads), '-x', index,
                 '--interleaved', '-'],
                stdin=trim.stdout, stdout=subprocess.PIPE, stderr=align_log,
            ) as mapping:
                trim.stdout.close()
                with subprocess.Popen(
                    ['samtools', 'view', '-u', '-F', str(EXCLUDE_FLAGS), '-q', str(MIN_MAPQ), '-'],
                    stdin=mapping.stdout, stdout=subprocess.PIPE,
                ) as filtered:
                    mapping.stdout.close()
                    with subprocess.Popen(
                        ['samtools', 'sort', '-m', '128M', '-o', bam, '-'],
                        stdin=filtered.stdout,
                    ) as sort:
                        filtered.stdout.close()
                        statuses = [sort.wait(), filtered.wait(), mapping.wait(), trim.wait()]
    if any(statuses):
        raise RuntimeError(f'Alignment failed (sort/view/bowtie2/fastp {statuses}); logs in {folder}')
    reads = json.loads(qc.read_text())['summary']['after_filtering']['total_reads']
    if not reads:
        raise ValueError('FASTQ processing yielded zero usable reads')
    return bam, reads


def quantify(bam, features):
    subprocess.run(['samtools', 'index', bam], check=True)
    counts = {}
    for row in subprocess.check_output(['samtools', 'idxstats', bam], text=True).splitlines():
        ref, length, count, _ = row.split('\t')
        if ref != '*':
            counts[ref] = dict(length=int(length), mapped_reads=int(count))
    covered = defaultdict(set)
    for row in subprocess.check_output(['samtools', 'depth', '-aa', bam], text=True).splitlines():
        ref, position, depth = row.split('\t')
        if int(depth) > 0:
            covered[ref].add(int(position) - 1)
    for ref, metrics in counts.items():
        positions = covered[ref]
        metrics['covered_positions'] = sorted(positions)
        for gene in features[ref]:
            if int(gene['end']) > metrics['length']:
                raise ValueError(f'Gene exceeds reference length: {gene}')
    return counts


def profile(run, files, work, index, features, signature, threads):
    destination = work / 'runs' / f'{run}.json'
    if destination.exists():
        if json.loads(destination.read_text())['signature'] != signature:
            raise ValueError(f'{run}: previous result used other inputs or options; choose a new --work-dir')
        return
    folder = work / 'scratch' / run
    folder.mkdir(parents=True, exist_ok=True)
    mates = [checked_fastq(spec, folder) for spec in files]
    bam, reads = align(mates, folder, index, threads)
    record = dict(signature=signature, run=run, field_sample=files[0]['field_sample'],
                  clean_reads=reads, clusters=quantify(bam, features))
    temporary = destination.with_suffix('.json.part')
    temporary.write_text(json.dumps(record, sort_keys=True) + '\n')
    temporary.replace(destination)
    shutil.rmtree(folder)
    print(f'{run}: {reads:,} cleaned reads; {sum(m["mapped_reads"] for m in record["clusters"].values())} assigned reads',
          flush=True)


def run_configuration():
    paths = {
        'references': INPUTS / 'references.fna',
        'features': INPUTS / 'reference_genes.tsv',
        'fastq_manifest': INPUTS / 'fastq_manifest.tsv',
    }
    versions = {}
    for name in ('bowtie2', 'samtools', 'fastp'):
        version = subprocess.run([name, '--version'], check=True, text=True, capture_output=True)
        versions[name] = (version.stdout or version.stderr).splitlines()[0]
        if name == 'bowtie2':
            versions[name] = versions[name].split(' version ', 1)[-1]
    return dict(inputs={key: sha256(path) for key, path in paths.items()}, versions=versions,
                mapping=ALIGNMENT, min_mapq=MIN_MAPQ, exclude_flags=EXCLUDE_FLAGS,
                fastp='paired-end adapter and quality filtering with tool defaults',
                profiling_code_sha256=sha256(Path(__file__)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work-dir', type=Path, default=ROOT / '.local/profiling')
    parser.add_argument('--jobs', type=int, default=1, help='Maximum simultaneous runs and FASTQ pairs on disk')
    parser.add_argument('--threads', type=int, default=2, help='Threads per tool, per run')
    parser.add_argument('--sample', action='append', help='Process selected field sample(s); default is the full cohort')
    args = parser.parse_args()
    require(args.jobs > 0 and args.threads > 0, '--jobs and --threads must be positive')
    files, features = defaultdict(list), defaultdict(list)
    for row in read_table(INPUTS / 'fastq_manifest.tsv'):
        files[row['run']].append(row)
    for row in read_table(INPUTS / 'reference_genes.tsv'):
        features[row['reference']].append(row)
    for run, items in files.items():
        require(sorted(r['mate'] for r in items) == ['1', '2']
                and len({r['field_sample'] for r in items}) == 1, f'Invalid FASTQ pair: {run}')
        items.sort(key=lambda r: r['mate'])
    if args.sample:
        require(set(args.sample) <= {items[0]['field_sample'] for items in files.values()}, 'Unknown field sample')
        files = {run: items for run, items in files.items() if items[0]['field_sample'] in args.sample}
    work = args.work_dir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    with (work / 'run.lock').open('w') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            parser.error(f'Analysis already running in {work}')
        (work / 'runs').mkdir(exist_ok=True)
        configuration = run_configuration()
        payload = json.dumps(configuration, sort_keys=True)
        signature = hashlib.sha256(payload.encode()).hexdigest()
        config_path = work / 'configuration.json'
        if config_path.exists():
            require(json.loads(config_path.read_text()) == configuration,
                    'Configuration differs from completed runs; choose a new --work-dir')
        else:
            config_path.write_text(payload + '\n')
        index = work / 'reference'
        if not Path(f'{index}.rev.2.bt2').exists():
            with (work / 'index.log').open('w') as log:
                subprocess.run(['bowtie2-build', INPUTS / 'references.fna', index],
                               check=True, stdout=log, stderr=log)
        def process(item):
            run, items = item
            try:
                profile(run, items, work, index, features, signature, args.threads)
            except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as exc:
                return run, str(exc)
            return None
        queue = iter(files.items())
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            while batch := list(islice(queue, args.jobs)):
                failures = [result for result in pool.map(process, batch) if result]
                for run, error in failures:
                    print(f'FAILED {run}: {error}', flush=True)
                require(not failures, 'At least one run failed. Fix the error and resume from the same work directory.')



if __name__ == '__main__':
    main()
