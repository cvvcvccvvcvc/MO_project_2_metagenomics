"""Calculate coverage, detection and prevalence from completed run records."""

import argparse
from collections import defaultdict
import hashlib
from itertools import product
import json
from pathlib import Path
from statistics import mean

from common import ROOT, profiling_cohort, read_table, require, unique_by, write_table


INPUTS = ROOT / 'data/04_bgc_profiling'
# Operational rule adapted from Zhang et al. (2023), DOI 10.1186/s40168-023-01540-y.
# A gene is covered when reads span at least half its bases. Detect a candidate
# if >50% of its selected biosynthetic genes are covered, with A and C required.
MIN_GENE_BREADTH = 0.5


def sample_metrics(records, reference, features):
    reads = sum(record['clean_reads'] for record in records)
    metrics = [record['clusters'][reference] for record in records]
    (length,) = {row['length'] for row in metrics}
    mapped = sum(row['mapped_reads'] for row in metrics)
    covered = set().union(*(row['covered_positions'] for row in metrics))
    core_positions, gene_breadths = set(), {}
    for gene in features:
        positions = set(range(int(gene['start']), int(gene['end'])))
        core_positions.update(positions)
        gene_breadths[gene['role']] = len(positions & covered) / len(positions)
    detected_genes = {role for role, breadth in gene_breadths.items() if breadth >= MIN_GENE_BREADTH}
    if {'A', 'C'} <= detected_genes and 2 * len(detected_genes) > len(gene_breadths):
        status = 'detected'
    elif mapped:
        status = 'unresolved'
    else:
        status = 'not_detected'
    return dict(clean_reads=reads, mapped_reads=mapped, rpkm=mapped * 1e9 / (length * reads),
                interval_breadth=len(covered) / length, gene_union_breadth=len(core_positions & covered) / len(core_positions),
                gene_breadths=json.dumps(gene_breadths, separators=(',', ':'), sort_keys=True), status=status)


def summarize(cohort, references, genes, records):
    measures = []
    for field, sample in cohort.items():
        sample_runs = sample['run_accessions'].split(';')
        complete = all(run in records for run in sample_runs)
        for reference in references:
            row = dict(field_sample=field, habitat=sample['habitat'], reference=reference)
            measured = sample_metrics([records[run] for run in sample_runs], reference, genes[reference]) if complete else {
                'clean_reads': '', 'mapped_reads': '', 'rpkm': '', 'interval_breadth': '',
                'gene_union_breadth': '', 'gene_breadths': '', 'status': 'unprocessed',
            }
            measures.append(row | measured)
    pairs = defaultdict(list)
    for row in measures:
        pairs[row['habitat'], row['reference']].append(row)
    habitats = list(dict.fromkeys(row['habitat'] for row in references.values()))
    summary = []
    for habitat, reference in product(habitats, references):
        rows = pairs[habitat, reference]
        origin = references[reference]
        analysed = [row for row in rows if row['status'] != 'unprocessed']
        n = sum(row['status'] == 'detected' for row in analysed)
        N = len(analysed)
        seed = next((row['status'] for row in rows if row['field_sample'] == origin['field_sample']), '')
        summary.append(dict(habitat=habitat, reference=reference, source_habitat=origin['habitat'],
                            source_sample=origin['field_sample'], source_status=seed,
                            detected=n, analysed=N, total=len(rows),
                            percent=100 * n / N if N else '',
                            mean_rpkm=mean(row['rpkm'] for row in analysed) if N else ''))
    return measures, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work-dir', type=Path, default=ROOT / '.local/profiling')
    parser.add_argument('--output-dir', type=Path, default=ROOT / 'results/bgc_profiling')
    parser.add_argument('--partial', action='store_true', help='Allow an explicitly labelled progress report')
    args = parser.parse_args()
    cohort, exclusions = profiling_cohort()
    references = unique_by(read_table(INPUTS / 'reference_sources.tsv'), 'reference')
    genes = defaultdict(list)
    for row in read_table(INPUTS / 'reference_genes.tsv'):
        genes[row['reference']].append(row)
    configuration = json.loads((args.work_dir / 'configuration.json').read_text())
    signature = hashlib.sha256(json.dumps(configuration, sort_keys=True).encode()).hexdigest()
    records = {}
    for field, sample in cohort.items():
        for run in sample['run_accessions'].split(';'):
            path = args.work_dir / 'runs' / f'{run}.json'
            if not path.exists():
                require(args.partial, f'Missing {run}. Complete the cohort or choose --partial for a progress report.')
                continue
            record = json.loads(path.read_text())
            require(record['signature'] == signature and record['run'] == run and record['field_sample'] == field
                    and record['clusters'].keys() == references.keys() and record['clean_reads'] > 0,
                    f'Incompatible metrics in {path}')
            records[run] = record
    require(records, 'No completed run records.')
    measures, summary = summarize(cohort, references, genes, records)
    partial = any(row['status'] == 'unprocessed' for row in measures)
    output = args.output_dir / 'partial' if partial else args.output_dir
    write_table(output / 'measurements.tsv', measures, list(measures[0]))
    write_table(output / 'summary.tsv', summary, list(summary[0]))
    matrix = {}
    for row in summary:
        cell = (f'{row["detected"]}/{row["analysed"]} ({row["percent"]:.1f}%); '
                f'RPKM {row["mean_rpkm"]:.4g}') if row['analysed'] else 'NA'
        matrix.setdefault(row['habitat'], {'habitat': row['habitat']})[row['source_sample']] = cell
    write_table(output / 'matrix.tsv', matrix.values(), list(next(iter(matrix.values()))))
    (output / 'methods.json').write_text(json.dumps(dict(
        incomplete=partial, analysed_runs=len(records), planned_samples=len(cohort) + len(exclusions),
        technical_exclusions=list(exclusions.values()), mapping=configuration,
        detection=dict(min_gene_breadth=MIN_GENE_BREADTH, fraction_of_genes_strictly_greater_than=0.5,
                       required_roles=['A', 'C']),
    ), indent=2) + '\n')
    print(f'{len(records)} runs, {len(measures)} sample × reference rows, {len(summary)} habitat × reference cells.')


if __name__ == '__main__':
    main()
