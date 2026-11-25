"""Recover missing cohort FASTQ files using checked ENA byte ranges."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import hashlib
from http.client import HTTPException
from pathlib import Path
import shutil
import time
from urllib.error import URLError
from urllib.request import Request, urlopen

from common import ROOT, profiling_cohort, read_table, require

GIB = 1024 ** 3
RANGE_SIZE = 128 * 1024 ** 2
BUFFER_SIZE = 1024 ** 2
RETRIES = 12


class TransferError(RuntimeError):
    """A response could not provide the requested bytes."""


def append_range(url, target, start, end, total):
    expected = f'bytes {start}-{end}/{total}'
    request = Request(url, headers={'Range': f'bytes={start}-{end}', 'Accept-Encoding': 'identity'})
    try:
        response = urlopen(request, timeout=45)
    except (URLError, TimeoutError, HTTPException) as exc:
        raise TransferError(str(exc)) from exc
    with response:
        if response.status != 206 or response.headers.get('Content-Range') != expected:
            raise TransferError(f'Expected HTTP 206 and Content-Range {expected}, received '
                                f'{response.status} / {response.headers.get("Content-Range")}')
        with target.open('ab') as output:
            while start <= end:
                try:
                    chunk = response.read(min(BUFFER_SIZE, end - start + 1))
                except (OSError, HTTPException) as exc:
                    raise TransferError(str(exc)) from exc
                if not chunk:
                    raise TransferError(f'Response ended at byte {start}, expected through {end}')
                output.write(chunk)
                start += len(chunk)


def matches(path, spec):
    if not path.exists() or path.stat().st_size != int(spec['bytes']):
        return False
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'md5').hexdigest() == spec['md5']


def recover(spec, path, http):
    if matches(path, spec):
        return
    if path.exists():
        path.unlink()
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_suffix('.gz.range.part')
    url = spec['url']
    if http:
        url = 'http://' + url.removeprefix('https://')
    total = int(spec['bytes'])
    failures = 0
    while (start := partial.stat().st_size if partial.exists() else 0) < total:
        end = min(start + RANGE_SIZE, total) - 1
        try:
            append_range(url, partial, start, end, total)
        except TransferError as exc:
            if failures >= RETRIES:
                raise
            delay = min(30 * 2 ** failures, 4 * 3600)
            failures += 1
            print(f'{path.name}: range from {start} failed ({exc}); retry {failures}/{RETRIES} '
                  f'in {delay} s', flush=True)
            time.sleep(delay)
        else:
            failures = 0
    if not matches(partial, spec):
        partial.unlink()
        raise ValueError(f'{path.name}: complete recovery did not match ENA size or MD5')
    partial.replace(path)
    print(f'Verified {path.name} ({total} bytes, MD5 matched).', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work-dir', type=Path, required=True)
    parser.add_argument('--jobs', type=int, default=8)
    parser.add_argument('--scratch-budget-gib', type=int, default=48)
    parser.add_argument('--http', action='store_true', help='Try HTTP on the same ENA host')
    args = parser.parse_args()
    require(args.jobs > 0 and args.scratch_budget_gib > 0, 'Job and disk limits must be positive')
    work = args.work_dir.resolve()
    require((work / 'configuration.json').is_file(), 'Point --work-dir to a previously started profiling run')
    scratch = work / 'scratch'
    cohort, _ = profiling_cohort()
    manifest = read_table(ROOT / 'data/04_bgc_profiling/fastq_manifest.tsv')
    with (work / 'run.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            parser.error(f'Another profiling process is using {work}')
        pending = []
        for spec in manifest:
            run, mate = spec['run'], spec['mate']
            if spec['field_sample'] in cohort and not (work / 'runs' / f'{run}.json').exists():
                require(spec['url'].startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/'),
                        'Unexpected FASTQ endpoint in manifest')
                pending.append((spec, scratch / run / f'{run}_{mate}.fastq.gz'))
        existing = sum(p.stat().st_size for p in scratch.rglob('*') if p.is_file())
        additional = 0
        for spec, path in pending:
            staged = path.with_suffix('.gz.range.part')
            # Complete files are replaced in place if they fail verification.
            reusable = sum(p.stat().st_size for p in (path, staged) if p.exists())
            additional += max(0, int(spec['bytes']) - reusable)
        require(existing + additional <= args.scratch_budget_gib * GIB,
                f'Recovery would require {(existing + additional) / GIB:.2f} GiB in scratch')
        require(shutil.disk_usage(work).free >= additional + 15 * GIB, 'Insufficient filesystem space for recovery')
        print(f'{len(pending)} files for unfinished samples; restoring via '
              f'{"HTTP" if args.http else "HTTPS"} with size and MD5 verification.', flush=True)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            # Continue the rest even if a file eventually exhausts its retries.
            futures = [pool.submit(recover, spec, path, args.http) for spec, path in pending]
            failed = []
            for (_, path), future in zip(pending, futures, strict=True):
                try:
                    future.result()
                except (OSError, TransferError, ValueError) as exc:
                    failed.append(path.name)
                    print(f'FAILED {path.name}: {exc}', flush=True)
        require(not failed, f'{len(failed)} FASTQ files remain unverified')


if __name__ == '__main__':
    main()
