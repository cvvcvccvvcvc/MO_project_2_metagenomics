"""Build the profiling reference and paired-read manifest from pinned inputs."""

import argparse
import hashlib
from pathlib import Path

from common import ROOT, read_table, require, sha256, unique_by, write_table


COHORT = ROOT / 'data/03_cohort_selection'
INPUTS = ROOT / 'data/04_bgc_profiling'
STUDY = 'PRJNA1071982'
ENA_REPORT = (
    'https://www.ebi.ac.uk/ena/portal/api/filereport'
    '?accession=PRJNA1071982&result=read_run&fields=run_accession,sample_accession,'
    'library_strategy,library_source,library_layout,instrument_platform,fastq_ftp,'
    'fastq_bytes,fastq_md5,base_count'
)
COMPLEMENT = str.maketrans('ACGT', 'TGCA')


def fasta_records(path):
    name, chunks = None, []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line)
        if name is not None:
            yield name, ''.join(chunks)


def references(contexts):
    """Transfer only the published run's selected loci, checking the catalogue DNA hashes."""
    selections = read_table(COHORT / 'selected_mags.tsv')
    origins = {}
    for path in sorted(contexts.glob('*/windows.fna')):
        for locus, window in fasta_records(path):
            if locus in {row['locus_id'] for row in selections}:
                require(locus not in origins, f'Duplicate source window: {locus}')
                origins[locus] = path, window.upper()
    fasta, features, sources = [], [], []
    for row in selections:
        locus, reference = row['locus_id'], row['genome_id']
        require(locus in origins, f'Missing source window: {locus}')
        path, window = origins[locus]
        feature_path = path.with_name('features.tsv')
        source_genes = unique_by(
            [gene for gene in read_table(feature_path) if gene['locus_id'] == locus], 'query_id'
        )
        start, end, window_start = (int(row[k]) for k in ('core_start', 'core_end', 'window_start'))
        sequence = window[start - window_start:end - window_start]
        require(len(sequence) == end - start and set(sequence) <= set('ACGT'), f'Invalid core DNA: {locus}')
        catalogue_dna = sequence.translate(COMPLEMENT)[::-1] if row['C_strand'] == '-1' else sequence
        require(hashlib.sha256(catalogue_dna.encode()).hexdigest() == row['core_sha256'],
                f'Core hash disagrees with catalogue: {locus}')
        # The reference stays in contig orientation. The catalogue hash orients DNA to C.
        fasta.extend([f'>{reference}', *[sequence[i:i + 80] for i in range(0, len(sequence), 80)]])
        for role, gene_id in zip(row['architecture'].split('-'), row['chosen_core_gene_ids'].split(';'), strict=True):
            gene = source_genes[gene_id]
            gene_start, gene_end = int(gene['start']), int(gene['end'])
            require(start <= gene_start < gene_end <= end, f'Feature outside core: {gene_id}')
            features.append(dict(reference=reference, role=role, start=gene_start - start,
                                 end=gene_end - start, source_gene_id=gene_id))
        sources.append(dict(reference=reference, locus_id=locus, assembly=row['mfd_assembly'],
                            contig=row['contig'], contig_start=start, contig_end=end,
                            c_strand=row['C_strand'], field_sample=row['review_field_sample'],
                            habitat=row['mfd_habitat'], architecture=row['architecture'],
                            catalogue_core_sha256=row['core_sha256'],
                            source_window=str(path.relative_to(contexts)), window_file_sha256=sha256(path),
                            source_features=str(feature_path.relative_to(contexts)),
                            features_file_sha256=sha256(feature_path)))
    INPUTS.mkdir(parents=True, exist_ok=True)
    (INPUTS / 'references.fna').write_text('\n'.join(fasta) + '\n')
    write_table(INPUTS / 'reference_sources.tsv', sources, list(sources[0]))
    write_table(INPUTS / 'reference_genes.tsv', features, list(features[0]))
    print(f'Checked {len(sources)} reference hashes and transferred {len(features)} core genes.')


def samples(report):
    cohort = read_table(COHORT / 'samples.tsv')
    target_runs = {acc for row in cohort for acc in row['run_accessions'].split(';')}
    runs = unique_by([run for run in read_table(report) if run['run_accession'] in target_runs], 'run_accession')
    require(target_runs == runs.keys(), f'ENA report missing runs: {sorted(target_runs - runs.keys())}')
    used = set()
    files = []
    for row in cohort:
        for accession in row['run_accessions'].split(';'):
            run = runs[accession]
            require(accession not in used and run['sample_accession'] in row['biosamples'].split(';'),
                    f'Inconsistent sample join: {accession}')
            used.add(accession)
            require(tuple(run[k] for k in ('library_strategy', 'library_source', 'library_layout',
                                          'instrument_platform')) == ('WGS', 'METAGENOMIC', 'PAIRED', 'ILLUMINA'),
                    f'Unexpected library: {accession}')
            urls, sizes, hashes = (run[k].split(';') for k in ('fastq_ftp', 'fastq_bytes', 'fastq_md5'))
            for mate, (url, size, digest) in enumerate(zip(urls, sizes, hashes, strict=True), 1):
                require(mate <= 2 and url.startswith('ftp.sra.ebi.ac.uk/vol1/fastq/')
                        and url.endswith(f'/{accession}_{mate}.fastq.gz') and len(digest) == 32 and int(size) > 0,
                        f'Missing or unexpected FASTQ metadata: {accession}')
                files.append(dict(field_sample=row['field_sample'], run=accession, mate=mate,
                                  url=f'https://{url}', bytes=size, md5=digest))
            require(len(urls) == 2, f'Expected two FASTQ mates: {accession}')
    write_table(INPUTS / 'fastq_manifest.tsv', files, list(files[0]))
    print(f'{len(cohort)} samples, {len(files)} FASTQ files, {sum(int(f["bytes"]) for f in files)/1e9:.3f} GB.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--contexts', type=Path, help='Project 1 discovery/contexts directory for snapshot import')
    parser.add_argument('--ena-report', type=Path, help=f'ENA file report for {STUDY}: {ENA_REPORT}')
    args = parser.parse_args()
    if not (args.contexts or args.ena_report):
        parser.error('supply --contexts and/or --ena-report')
    if args.contexts:
        references(args.contexts)
    if args.ena_report:
        samples(args.ena_report)


if __name__ == '__main__':
    main()
