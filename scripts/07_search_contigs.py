"""Find reference BGC nucleotide loci in existing metagenomic assemblies."""

import argparse
from collections import defaultdict
import csv
import fcntl
import gzip
import hashlib
from itertools import product
import json
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
import time

from common import ROOT, read_table, require, sha256, source, source_registry, unique_by, write_table


REFERENCES = ROOT / 'data/04_bgc_profiling'
COHORT = ROOT / 'data/03_cohort_selection/samples.tsv'
BLAST_COLUMNS = 'saccver qseqid qstart qend sstart send qlen pident bitscore btop'.split()
MIN_IDENTITY = 90.0
MIN_COVERAGE = 0.90
EVALUE = '1e-10'
RETRYABLE_CURL_CODES = {5, 6, 7, 18, 22, 28, 35, 52, 55, 56, 92}
GIB = 1024 ** 3


def study_assemblies():
    registry = source_registry()
    cohort = unique_by(read_table(COHORT), 'field_sample')
    catalogue = read_table(source('mfd_long_samples', registry))
    report = unique_by(read_table(source('mfd_ena_assemblies', registry)), 'analysis_accession')
    selected = unique_by([row for row in catalogue if row['fieldsample_barcode'] in cohort],
                         'fieldsample_barcode')
    require({row['ENA_assembly'] for row in selected.values()} == report.keys(),
            'Frozen ENA assembly accessions differ from the long-read subset of the cohort.')
    samples = {}
    for field, row in selected.items():
        accession = row['ENA_assembly']
        record = report[accession]
        address = record['submitted_ftp']
        require(address == f'ftp.sra.ebi.ac.uk/vol1/analysis/{accession[:6]}/{accession}/{field}.fasta.gz',
                f'Unexpected assembly URL: {accession}')
        samples[field] = dict(field_sample=field, habitat=cohort[field]['habitat'], assembly=accession,
                              biosample=record['sample_accession'], url=f'https://{address}',
                              bytes=int(record['submitted_bytes']), md5=record['submitted_md5'])
    return samples


def local_assemblies(manifest):
    rows = read_table(manifest)
    required = ('field_sample', 'habitat', 'assembly', 'path')
    require(rows and all(all(row.get(key) for key in required) for row in rows),
            f'Expected nonempty {", ".join(required)} columns in {manifest}.')
    samples = unique_by(rows, 'field_sample')
    for field, row in samples.items():
        path = (manifest.parent / row['path']).resolve()
        require(path.is_file(), f'Assembly for {field} does not exist: {path}')
        row.update(path=str(path), sha256=sha256(path))
    return samples


def load_references(folder):
    fasta = folder / 'references.fna'
    lengths = {}
    for line in fasta.read_text().splitlines():
        if line.startswith('>'):
            tokens = line[1:].split()
            require(tokens and '|' not in tokens[0], f'Expected a plain reference ID in {fasta}')
            reference = tokens[0]
            require(reference not in lengths, f'Duplicate FASTA reference: {reference}')
            lengths[reference] = 0
        elif line.strip():
            require(lengths and re.fullmatch(r'[ACGTRYSWKMBDHVN]+', line.strip(), re.I),
                    f'Expected nucleotide FASTA in {fasta}')
            lengths[reference] += len(line.strip())
    require(lengths and all(lengths.values()), f'Empty reference sequence in {fasta}')
    features = defaultdict(dict)
    genes = folder / 'reference_genes.tsv'
    for row in read_table(genes):
        ref, role = row['reference'], row['role']
        start, end = int(row['start']), int(row['end'])
        require(ref in lengths and role and 0 <= start < end <= lengths[ref] and role not in features[ref],
                f'Invalid or duplicate feature: {row}')
        features[ref][role] = start, end
    require(all({'A', 'C'} <= features[ref].keys() for ref in lengths), 'Every reference needs A and C features.')
    sources_path = folder / 'reference_sources.tsv'
    origins = unique_by(read_table(sources_path), 'reference') if sources_path.exists() else {}
    require(origins.keys() <= lengths.keys(), 'Reference origins contain an unknown FASTA ID.')
    inputs = {path.name: sha256(path) for path in (fasta, genes, sources_path) if path.exists()}
    return fasta, lengths, features, origins, inputs


def fetch_assembly(spec, file, reserve):
    partial = file.with_suffix('.gz.part')
    existing = file if file.exists() else partial
    expected = spec['bytes']
    remaining = max(0, expected - (existing.stat().st_size if existing.exists() else 0))
    if shutil.disk_usage(file.parent).free < remaining + reserve:
        raise ValueError(f'{spec["assembly"]}: insufficient scratch space; free space and resume.')
    if not file.exists():
        command = ['curl', '--fail', '--silent', '--show-error', '--location',
                   '--connect-timeout', '20', '--speed-limit', '10240', '--speed-time', '120',
                   '--continue-at', '-', '--output', partial, spec['url']]
        for attempt in range(13):
            if partial.exists() and partial.stat().st_size == expected:
                break
            result = subprocess.run(command)
            if result.returncode == 0:
                break
            if result.returncode not in RETRYABLE_CURL_CODES or attempt == 12:
                result.check_returncode()
            delay = min(30 * 2 ** attempt, 4 * 60 * 60)
            print(f'{spec["assembly"]}: transfer failed, retry {attempt + 1}/12 in {delay} s', flush=True)
            time.sleep(delay)
    staged = file if file.exists() else partial
    with staged.open('rb') as stream:
        valid = staged.stat().st_size == expected and hashlib.file_digest(stream, 'md5').hexdigest() == spec['md5']
    if not valid:
        staged.unlink()
        raise ValueError(f'{spec["assembly"]}: ENA file failed size or MD5 verification.')
    if staged == partial:
        partial.replace(file)
    return file


def search(fasta, database, output, threads, ref_count):
    # Search the small, fixed reference database. Assembly contigs stream as BLAST queries.
    command = ['blastn', '-task', 'blastn', '-db', database, '-query', fasta, '-evalue', EVALUE,
               '-num_threads', str(threads), '-max_target_seqs', str(max(5, ref_count)),
               '-outfmt', '6 ' + ' '.join(BLAST_COLUMNS), '-out', output]
    with fasta.open('rb') as file:
        compressed = file.read(2) == b'\x1f\x8b'
    with (gzip.open(fasta, 'rb') if compressed else fasta.open('rb')) as file:
        header = file.readline().strip()
        sequence = file.readline().strip()
        if not (header.startswith(b'>') and len(header) > 1
                and re.fullmatch(rb'[ACGTRYSWKMBDHVN]+', sequence, re.I)):
            raise ValueError(f'Expected nucleotide FASTA with a nonempty first contig: {fasta}')
    if compressed:
        command[command.index('-query') + 1] = '-'
        with subprocess.Popen(['gzip', '-dc', fasta], stdout=subprocess.PIPE) as decompressor:
            try:
                subprocess.run(command, stdin=decompressor.stdout, check=True)
            finally:
                decompressor.stdout.close()
            if decompressor.wait():
                raise ValueError(f'Could not decompress {fasta}')
    else:
        subprocess.run(command, check=True)


def covered_reference(row):
    """Translate BLAST traceback to covered 0-based reference positions, excluding gaps."""
    position = int(row['sstart']) - 1
    direction = 1 if int(row['send']) >= int(row['sstart']) else -1
    covered = set()
    for token in re.findall(r'\d+|..', row['btop']):
        if token.isdigit():
            count = int(token)
            covered.update(range(position, position + direction * count, direction))
            position += direction * count
        elif token[1] != '-':
            if token[0] != '-':
                covered.add(position)
            position += direction
    if position != int(row['send']) - 1 + direction:
        raise ValueError(f'Invalid BLAST traceback: {row}')
    return covered


def measurements(path, lengths, features):
    best = {}
    with path.open(newline='') as file:
        for row in csv.DictReader(file, delimiter='\t', fieldnames=BLAST_COLUMNS):
            ref = row['saccver']
            positions = covered_reference(row)
            interval = len(positions) / lengths[ref]
            genes = {role: len(positions.intersection(range(start, end))) / (end - start)
                     for role, (start, end) in features[ref].items()}
            identity = float(row['pident'])
            recovered = (identity >= MIN_IDENTITY and interval >= MIN_COVERAGE
                         and min(genes.values()) >= MIN_COVERAGE)
            rank = recovered, float(row['bitscore'])
            if ref not in best or rank > best[ref][0]:
                start, end = sorted((int(row['qstart']), int(row['qend'])))
                same_strand = ((int(row['sstart']) <= int(row['send']))
                               == (int(row['qstart']) <= int(row['qend'])))
                orientation = '+' if same_strand else '-'
                best[ref] = rank, dict(status='recovered' if recovered else 'partial_match',
                                       contig=row['qseqid'], contig_start=start - 1, contig_end=end,
                                       strand=orientation, edge_distance=min(start - 1, int(row['qlen']) - end),
                                       identity=identity, interval_coverage=interval, gene_coverage=genes)
    return {ref: best[ref][1] if ref in best else {'status': 'no_match'} for ref in lengths}


def write_reports(output, samples, lengths, origins, results, config):
    rows, groups = [], defaultdict(list)
    for field, ref in product(samples, lengths):
        sample = samples[field]
        hit = results[field][ref] if field in results else {'status': 'unprocessed'}
        row = dict(field_sample=field, habitat=sample['habitat'], assembly=sample['assembly'], reference=ref)
        row.update(hit)
        if 'gene_coverage' in hit:
            row['gene_coverage'] = json.dumps(hit['gene_coverage'], sort_keys=True)
        rows.append(row)
        groups[sample['habitat'], ref].append(row)
    fields = ['field_sample', 'habitat', 'assembly', 'reference', 'status', 'contig', 'contig_start',
              'contig_end', 'strand', 'edge_distance', 'identity', 'interval_coverage', 'gene_coverage']
    summary, matrix = [], []
    habitat_order = [row['habitat'] for row in origins.values() if row.get('habitat')]
    sample_habitats = {row['habitat'] for row in samples.values()}
    habitats = dict.fromkeys([*habitat_order, *(row['habitat'] for row in samples.values())])
    for habitat in (name for name in habitats if name in sample_habitats):
        cells = {'habitat': habitat}
        for ref in lengths:
            group = groups[habitat, ref]
            known = origins.get(ref, {}).get('field_sample', '')
            n = sum(row['status'] == 'recovered' for row in group)
            analysed = sum(row['status'] != 'unprocessed' for row in group)
            origin_status = next((row['status'] for row in group if row['field_sample'] == known), '')
            summary.append(dict(habitat=habitat, reference=ref, recovered=n, analysed=analysed,
                                total=len(group), origin_sample=known, origin_status=origin_status,
                                percent=100 * n / analysed if analysed else ''))
            cells[ref] = f'{n}/{analysed} ({100 * n / analysed:.1f}%)' if analysed else 'NA'
        matrix.append(cells)
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as staging:
        staged = Path(staging)
        write_table(staged / 'measurements.tsv', rows, fields)
        write_table(staged / 'summary.tsv', summary, list(summary[0]))
        write_table(staged / 'matrix.tsv', matrix, ['habitat', *lengths])
        (staged / 'methods.json').write_text(json.dumps(config | {'incomplete': len(results) != len(samples)},
                                                       indent=2) + '\n')
        subprocess.run(['Rscript', ROOT / 'scripts/plot_contig_recovery.R', staged], check=True)
        for path in staged.iterdir():
            path.replace(output / path.name)


def analyse(samples, selected, fasta, lengths, features, work, config, threads, reserve):
    configuration = work / 'configuration.json'
    payload = json.dumps(config, sort_keys=True)
    if configuration.exists():
        require(json.loads(configuration.read_text()) == config,
                f'Input, method or tool version changed. Choose a new work directory instead of {work}.')
    else:
        temporary = configuration.with_suffix('.json.part')
        temporary.write_text(payload + '\n')
        temporary.replace(configuration)
    database = work / 'references'
    # An interrupted build can leave some index files in place; only trust a completed build.
    marker = work / 'references.ready'
    if not marker.exists():
        subprocess.run(['makeblastdb', '-in', fasta, '-dbtype', 'nucl', '-parse_seqids', '-out', database],
                       check=True, stdout=subprocess.DEVNULL)
        marker.touch()
    results, failed = {}, []
    for field, spec in samples.items():
        target = work / f'{field}.json'
        if target.exists():
            results[field] = json.loads(target.read_text())
            require(results[field].keys() == lengths.keys(), f'Incomplete cached result: {target}')
        if field not in selected:
            continue
        downloaded = work / f'{field}.fasta.gz'
        if field in results:
            downloaded.unlink(missing_ok=True)
            continue
        raw = work / f'{field}.blast.tsv'
        try:
            path = Path(spec['path']) if 'path' in spec else fetch_assembly(spec, downloaded, reserve)
            print(f'{field}: searching {spec["assembly"]}', flush=True)
            search(path, database, raw, threads, len(lengths))
            result = measurements(raw, lengths, features)
            temporary = target.with_suffix('.json.part')
            temporary.write_text(json.dumps(result) + '\n')
            temporary.replace(target)
            results[field] = result
            downloaded.unlink(missing_ok=True)
        except (OSError, EOFError, ValueError, subprocess.CalledProcessError) as error:
            print(f'{field}: {error}', flush=True)
            failed.append(field)
        finally:
            raw.unlink(missing_ok=True)
    return results, failed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work-dir', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--assemblies', type=Path, help='Local TSV: field_sample, habitat, assembly, path')
    parser.add_argument('--references', type=Path, default=REFERENCES)
    parser.add_argument('--threads', type=int, default=2)
    parser.add_argument('--min-free-gib', type=int, default=0)
    parser.add_argument('--sample', action='append')
    args = parser.parse_args()
    require(args.threads >= 1 and args.min_free_gib >= 0, 'Threads must be positive; reserve cannot be negative.')
    samples = local_assemblies(args.assemblies) if args.assemblies else study_assemblies()
    require(samples and all(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*', key)
                            and row['habitat'] and row['assembly'] for key, row in samples.items()),
            'Provide at least one assembly with a safe field_sample, habitat and assembly ID.')
    selected = set(args.sample or samples)
    require(selected <= samples.keys(), f'Unknown samples: {sorted(selected - samples.keys())}')
    fasta, lengths, features, origins, inputs = load_references(args.references)
    versions = {name: subprocess.check_output([name, '-version'], text=True).splitlines()[0]
                for name in ('blastn', 'makeblastdb')}
    config = dict(assemblies=samples, references=inputs, code_sha256=sha256(Path(__file__)),
                  blast=versions, task='blastn', max_evalue=EVALUE, min_identity=MIN_IDENTITY,
                  min_reference_coverage=MIN_COVERAGE, min_gene_coverage=MIN_COVERAGE,
                  alignment_rule='one BLAST HSP; every annotated gene must pass',
                  coordinates='0-based half-open on the contig, reference strand in contig coordinates')
    work = args.work_dir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    with (work / 'run.lock').open('w') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            parser.error(f'Analysis already running in {work}')
        results, failed = analyse(samples, selected, fasta, lengths, features, work, config,
                                  args.threads, args.min_free_gib * GIB)
        if results:
            output = args.output_dir / 'partial' if len(results) < len(samples) else args.output_dir
            write_reports(output, samples, lengths, origins, results, config)
            print(f'{len(results)}/{len(samples)} assemblies reported in {output}', flush=True)
    require(not failed, 'Unfinished assemblies: ' + ', '.join(failed) + '. Resume with the same work directory.')
    if not args.assemblies and args.references.resolve() == REFERENCES:
        missing = [ref for ref, row in origins.items()
                   if row['field_sample'] in results and results[row['field_sample']][ref]['status'] != 'recovered']
        require(not missing, f'Known source loci were not recovered: {", ".join(missing)}. Review measurements.')


if __name__ == '__main__':
    main()
