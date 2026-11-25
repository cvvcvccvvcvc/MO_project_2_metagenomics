"""Compare focal microbiomes with screened background samples from the same habitat."""

import argparse
import csv
import json
from pathlib import Path
from platform import python_version
import subprocess
import tarfile
from tempfile import TemporaryDirectory

from common import ROOT, profiling_cohort, read_table, require, sha256, source, source_registry, unique_by, write_table


REFERENCES = ROOT / 'data/04_bgc_profiling/reference_sources.tsv'
COHORT = ROOT / 'data/03_cohort_selection/samples.tsv'
EXCLUSIONS = ROOT / 'decisions/04_profiling_exclusions.tsv'
PROFILE_MEMBER = './16S_18S_observational_tables/2025-02-13_MFD_arcbac_genus_count.csv'
R_SCRIPT = ROOT / 'scripts/compare_communities.R'


def select_samples(profiling):
    cohort, _ = profiling_cohort()
    origins = unique_by(read_table(REFERENCES), 'habitat')
    references = {row['reference'] for row in origins.values()}
    methods = json.loads((profiling / 'methods.json').read_text())
    require(methods['incomplete'] is False, 'Stage 9 requires a complete short-read report.')
    rows = read_table(profiling / 'measurements.tsv')
    pairs = {(row['field_sample'], row['reference']) for row in rows}
    require(len(rows) == len(pairs) and pairs == {(field, ref) for field in cohort for ref in references},
            'Short-read measurements do not match the cohort and reference snapshot.')
    selected = {}
    for row in rows:
        field = row['field_sample']
        habitat = cohort[field]['habitat']
        require(row['habitat'] == habitat, f'Conflicting habitat for {field}')
        origin = origins[habitat]
        if row['reference'] != origin['reference']:
            continue
        status = row['status']
        require(status in {'detected', 'not_detected', 'unresolved'}, f'Unexpected status for {field}: {status}')
        if field == origin['field_sample']:
            role = 'source_mag'
        elif status == 'detected':
            role = 'short_read_detection'
        elif status == 'not_detected':
            role = 'background'
        else:
            continue
        meta = cohort[field]
        require(meta['profile_present'] == 'yes', f'Missing atlas profile for {field}')
        selected[field] = dict(field_sample=field, habitat=habitat, reference=row['reference'],
                               role=role, mapping_status=status, clean_reads=int(row['clean_reads']),
                               latitude=float(meta['latitude']), longitude=float(meta['longitude']))
    for habitat, origin in origins.items():
        require(origin['field_sample'] in selected, f'Missing source MAG sample: {habitat}')
        require(sum(row['role'] == 'background' and row['habitat'] == habitat for row in selected.values()) >= 2,
                f'At least two background samples are required in {habitat}.')
    return selected


def extract_counts(archive, fields, output):
    """Stream the published table and keep only the requested sample columns."""
    with tarfile.open(archive, 'r|gz') as tar:
        for member in tar:
            if member.name != PROFILE_MEMBER:
                continue
            with (
                tar.extractfile(member) as table,
                output.open('w', encoding='utf-8', newline='') as subset,
            ):
                reader = csv.reader(line.decode('utf-8', errors='surrogateescape') for line in table)
                header = next(reader)
                require(len(header) == len(set(header)), 'Duplicate columns in atlas profile.')
                columns = {name: idx for idx, name in enumerate(header)}
                require(fields.keys() <= columns.keys(), 'Atlas profile lacks selected field IDs.')
                indices = [columns[field] for field in fields]
                writer = csv.writer(subset, delimiter='\t', lineterminator='\n')
                writer.writerow(['feature', *fields])
                retained = 0
                for feature, row in enumerate(reader, start=1):
                    require(len(row) == len(header), f'Invalid atlas count row {feature}.')
                    counts = [row[i] for i in indices]
                    require(all(value.isascii() and value.isdecimal() for value in counts),
                            f'Non-integer count in atlas feature {feature}.')
                    if any(value != '0' for value in counts):
                        writer.writerow([feature, *counts])
                        retained += 1
                require(retained > 0, 'Selected profiles contain no nonzero features.')
                return retained
    raise SystemExit(f'Atlas archive lacks {PROFILE_MEMBER}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profiling-dir', required=True, type=Path)
    parser.add_argument('--work-dir', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    args = parser.parse_args()
    samples = select_samples(args.profiling_dir)
    registry = source_registry()
    archive = source('mfd_profiles', registry)
    args.work_dir.mkdir(parents=True, exist_ok=True)
    args.output_dir.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.work_dir) as temporary, TemporaryDirectory(dir=args.output_dir.parent) as staging:
        work = Path(temporary)
        output = Path(staging)
        counts = work / 'counts.tsv'
        features = extract_counts(archive, samples, counts)
        write_table(work / 'samples.tsv', samples.values(), list(next(iter(samples.values()))))
        print(f'Prepared genus profiles for {len(samples)} samples and {features} observed features.', flush=True)
        subprocess.run(['Rscript', R_SCRIPT, work, output], check=True)
        versions = (output / 'software.tsv').read_text().splitlines()
        (output / 'software.tsv').unlink()
        inputs = {
            'measurements.tsv': sha256(args.profiling_dir / 'measurements.tsv'),
            'profiling_methods.json': sha256(args.profiling_dir / 'methods.json'),
            'reference_sources.tsv': sha256(REFERENCES),
            'samples.tsv': sha256(COHORT),
            '04_profiling_exclusions.tsv': sha256(EXCLUSIONS),
            archive.name: registry['mfd_profiles']['sha256'],
        }
        methods = dict(inputs_sha256=inputs, profile_member=PROFILE_MEMBER, retained_features=features,
                       transformation='square root of within-sample relative counts (Hellinger)',
                       distance='Bray-Curtis within each habitat', pcoa='Cailliez correction, ordination only',
                       percentile='100 * (below + 0.5 * ties) / N vs leave-one-out background medians',
                       purpose='descriptive comparison of focal samples, no hypothesis tests',
                       software=dict(Python=python_version(), **dict(line.split('\t') for line in versions)),
                       code_sha256={path.name: sha256(path) for path in (Path(__file__), R_SCRIPT)})
        (output / 'methods.json').write_text(json.dumps(methods, indent=2) + '\n')
        args.output_dir.mkdir(parents=True, exist_ok=True)
        for path in output.iterdir():
            path.replace(args.output_dir / path.name)
    print(f'Wrote community comparison to {args.output_dir}', flush=True)


if __name__ == '__main__':
    main()
