"""Shared file handling; Python standard library only."""

import csv
import hashlib
from pathlib import Path
import urllib.request


ROOT = Path(__file__).resolve().parents[1]


def require(condition, message):
    if not condition:
        raise SystemExit(message)


def sha256(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def read_table(path, delimiter='\t'):
    # One published MFD file has a non-UTF-8 byte outside the selected fields.
    with path.open(encoding='utf-8', errors='surrogateescape', newline='') as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def write_table(path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def unique_by(rows, key):
    result = {row[key]: row for row in rows}
    require(len(result) == len(rows), f'Duplicate {key}; resolve before continuing.')
    return result


def source_registry():
    return unique_by(read_table(ROOT / 'config/sources.tsv'), 'source_id')


def source(source_id, registry):
    """Use the frozen local response, or fetch a missing public source verbatim."""
    spec = registry[source_id]
    path = ROOT / spec['path']
    if path.exists():
        require(sha256(path) == spec['sha256'], f'Changed source: {path}. Review metadata; do not silently replace the snapshot.')
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.part')
    print(f'Downloading {spec["path"]}: {spec["purpose"]}', flush=True)
    try:
        request = urllib.request.Request(spec['url'], headers={'User-Agent': 'MO-metagenomics/1.0'})
        with urllib.request.urlopen(request, timeout=60) as response, temporary.open('wb') as output:
            while chunk := response.read(1024 * 1024):
                output.write(chunk)
        require(sha256(temporary) == spec['sha256'], f'Source changed upstream: {spec["url"]}. Review and version a new snapshot explicitly.')
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return path


def stage_sources(stage, registry):
    return {key: source(key, registry) for key, spec in registry.items() if spec['stage'] == stage}


def profiling_cohort():
    """Apply the recorded technical exclusions to short-read profiling only."""
    cohort = unique_by(read_table(ROOT / 'data/03_cohort_selection/samples.tsv'), 'field_sample')
    exclusions = unique_by(read_table(ROOT / 'decisions/04_profiling_exclusions.tsv'), 'field_sample')
    for field, row in exclusions.items():
        require(field in cohort and row['run_accessions'] == cohort[field]['run_accessions']
                and row['human_reason'].strip(), f'Invalid technical exclusion for {field}')
    return {field: sample for field, sample in cohort.items() if field not in exclusions}, exclusions
