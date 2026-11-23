"""Profile the frozen cohort against four BGCs. Resume from completed run records."""

import argparse
from collections import defaultdict, deque
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import fcntl
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import time

from common import ROOT, read_table, require, sha256


INPUTS = ROOT / 'data/04_bgc_profiling'
ALIGNMENT = ['--very-sensitive', '--no-unal']
MIN_MAPQ = 20
# Unmapped, secondary and supplementary records are excluded from read counts.
EXCLUDE_FLAGS = 4 | 256 | 2048
GIB = 1024 ** 3
# curl may return 18 (partial transfer) without retrying. Each invocation
# recalculates the offset from the partial file.
RETRYABLE_CURL_CODES = {5, 6, 7, 18, 22, 28, 35, 52, 55, 56, 92}
DOWNLOAD_RETRIES = 12
FIRST_RETRY_DELAY = 30
MAX_RETRY_DELAY = 4 * 60 * 60


def fastq_path(folder, spec):
    return folder / f'{spec["run"]}_{spec["mate"]}.fastq.gz'


def checked_fastq(spec, folder):
    path = fastq_path(folder, spec)
    if path.exists():
        verify_fastq(path, spec)
        return path
    temporary = path.with_suffix('.gz.part')
    command = ['curl', '--fail', '--silent', '--show-error', '--location',
               '--connect-timeout', '20', '--speed-limit', '10240', '--speed-time', '120',
               '--continue-at', '-', '--output', temporary, spec['url']]
    expected = int(spec['bytes'])
    for attempt in range(DOWNLOAD_RETRIES + 1):
        if temporary.exists() and temporary.stat().st_size == expected:
            break
        result = subprocess.run(command)
        if result.returncode == 0:
            break
        if result.returncode not in RETRYABLE_CURL_CODES or attempt == DOWNLOAD_RETRIES:
            result.check_returncode()
        delay = min(FIRST_RETRY_DELAY * 2 ** attempt, MAX_RETRY_DELAY)
        print(f'{path.name}: curl exit {result.returncode}; retry '
              f'{attempt + 1}/{DOWNLOAD_RETRIES} in {delay} s', flush=True)
        time.sleep(delay)
    verify_fastq(temporary, spec)
    temporary.replace(path)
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


def admission_error(scratch, candidates, budget, reserve):
    # Another worker can finish and remove its files while space is measured.
    existing = {}
    for path in scratch.rglob('*'):
        try:
            if path.is_file():
                existing[path] = path.stat().st_size
        except FileNotFoundError:
            continue
    additional = len(candidates) * GIB
    for run, files in candidates:
        for spec in files:
            path = fastq_path(scratch / run, spec)
            partial = existing.get(path.with_suffix('.gz.part'), 0)
            additional += max(0, int(spec['bytes']) - max(existing.get(path, 0), partial))
    total = sum(existing.values()) + additional
    if budget is not None and total > budget:
        return f'Planned scratch use is {total / GIB:.2f} GiB; cap is {budget / GIB:.2f} GiB.'
    free = shutil.disk_usage(scratch.parent).free
    if free < additional + reserve:
        return (f'Free on filesystem: {free / GIB:.2f} GiB; current and new runs plus reserve '
                f'require {(additional + reserve) / GIB:.2f} GiB.')
    return None


def process_queue(pending, process, jobs, scratch, budget, reserve):
    """Admit another run as soon as a worker and space are available."""
    pending = deque(pending)
    active = {}
    failed = []
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        while pending or active:
            while pending and len(active) < jobs:
                candidate = pending[0]
                problem = admission_error(scratch, [*active.values(), candidate], budget, reserve)
                if problem:
                    require(active, problem + ' Review space and resume.')
                    break
                pending.popleft()
                active[pool.submit(process, candidate)] = candidate
                print(f'Started {candidate[0]} ({len(active)} running, {len(pending)} queued).', flush=True)
            done, _ = wait(active, return_when=FIRST_COMPLETED)
            for future in done:
                active.pop(future)
                if failure := future.result():
                    run, error = failure
                    print(f'FAILED {run}: {error}', flush=True)
                    failed.append(run)
    require(not failed, f'Unfinished after processing all other runs: {", ".join(failed)}. '
            'Resume from the same work directory.')


def profile(run, files, work, index, features, signature, threads):
    destination = work / 'runs' / f'{run}.json'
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
    parser.add_argument('--scratch-budget-gib', type=int,
                        help='Cap for FASTQ staging and temporary alignment data')
    parser.add_argument('--min-free-gib', type=int, default=0,
                        help='Minimum filesystem free space outside the allowance for a batch')
    parser.add_argument('--sample', action='append', help='Process selected field sample(s); default is the full cohort')
    args = parser.parse_args()
    require(args.jobs > 0 and args.threads > 0, '--jobs and --threads must be positive')
    require(args.min_free_gib >= 0 and (args.scratch_budget_gib is None or args.scratch_budget_gib > 0),
            'Scratch budget must be positive and free-space reserve must be nonnegative')
    budget = args.scratch_budget_gib * GIB if args.scratch_budget_gib is not None else None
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
        scratch = work / 'scratch'
        pending = []
        for run, items in files.items():
            path = work / 'runs' / f'{run}.json'
            if not path.exists():
                pending.append((run, items))
                continue
            record = json.loads(path.read_text())
            require(record['signature'] == signature and record['run'] == run
                    and record['field_sample'] == items[0]['field_sample'] and record['clean_reads'] > 0,
                    f'Incompatible completed run record: {path}')
            leftover = scratch / run
            if leftover.exists():
                shutil.rmtree(leftover)
        print(f'{len(pending)} runs pending; {len(files) - len(pending)} already completed.', flush=True)
        process_queue(pending, process, args.jobs, scratch, budget, args.min_free_gib * GIB)


if __name__ == '__main__':
    main()
