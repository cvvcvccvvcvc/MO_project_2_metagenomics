"""Apply the recorded study choice; derive field samples and reads from MFD tables."""

from collections import defaultdict
import csv
import tarfile

from common import ROOT, read_table, require, source, source_registry, stage_sources, unique_by, write_table


def profile_columns(archive):
    # Inspect the published header without unpacking a ~760 MB count table.
    suffix = '/2025-02-13_MFD_arcbac_genus_count.csv'
    with tarfile.open(archive, 'r|gz') as stream:
        for member in stream:
            if member.name.endswith(suffix):
                with stream.extractfile(member) as table:
                    return set(next(csv.reader(line.decode('utf-8') for line in table)))
    raise SystemExit('Expected community count table missing from archive.')


def main():
    mags = unique_by(read_table(ROOT / 'data/02_verified_mags/mags.tsv'), 'genome_id')
    choice_path = ROOT / 'decisions/03_study_selection.tsv'
    require(choice_path.exists(), 'STOP: choose a study in decisions/03_study_selection.tsv after inspecting the MAGs.')
    choices = unique_by(read_table(choice_path), 'genome_id')
    require(mags.keys() == choices.keys(), 'STOP: each MAG needs an explicit include/exclude decision.')
    for row in choices.values():
        require(row['decision'] in {'include', 'exclude'} and row['reason'] and row['reviewed_on'], f'STOP: incomplete study choice for {row["genome_id"]}.')
    selected = [r for key, r in mags.items() if choices[key]['decision'] == 'include']
    require(selected, 'STOP: no study selected.')
    require(all(r['review_source_bioproject'] == 'PRJEB58634' for r in selected), 'This stage implements the reviewed MFD design only; define another study design explicitly.')
    registry = source_registry()
    paths = stage_sources('03', registry)
    bins = unique_by(read_table(paths['mfd_mag_metadata']), 'bin')
    long_samples = unique_by(read_table(paths['mfd_long_samples']), 'fieldsample_barcode')
    short_samples = unique_by(read_table(paths['mfd_short_samples']), 'fieldsample_barcode')
    libraries = read_table(paths['mfd_library_samples'], delimiter=',')
    profile_ids = profile_columns(paths['mfd_profiles'])
    run_index = read_table(paths['mfd_short_runs'])
    by_biosample = defaultdict(set)
    for run in run_index:
        if (run['library_strategy'], run['library_source'], run['instrument_platform']) == ('WGS', 'METAGENOMIC', 'ILLUMINA'):
            by_biosample[run['sample_accession']].add(run['run_accession'])
    field_biosamples = defaultdict(set)
    field_projects = defaultdict(set)
    for row in libraries:
        field_biosamples[row['fieldsample_barcode']].add(row['BioSample'])
        field_projects[row['fieldsample_barcode']].add(row['project_id'])
    detailed_runs = {}
    for key, path in paths.items():
        if key.endswith('_runs') and key != 'mfd_short_runs':
            for row in read_table(path):
                detailed_runs[row['run_accession']] = row
    seed_by_habitat = defaultdict(list)
    selected_rows, seed_reads = [], []
    settings = {(choices[r['genome_id']]['project_id'], choices[r['genome_id']]['sample_type']) for r in selected}
    require(len(settings) == 1, 'Mixed sampling designs need a separate explicit analysis.')
    project_id, sample_type = settings.pop()
    for row in selected:
        field = row['review_field_sample']
        info = bins[row['review_source_genome_or_strain']]
        require(info['fieldsample_barcode'] == field, f'MAG/sample mismatch: {field}.')
        require(long_samples[field]['ENA_ID'] == row['review_source_sample_alias'], f'Long-read sample mismatch: {field}.')
        long_runs = read_table(source(row['review_source_sample_alias'] + '_runs', registry))
        require(any(r['run_accession'] == row['review_source_wgs_run'] and
                    r['experiment_accession'] == long_samples[field]['ENA_reads'] and
                    r['sample_accession'] == row['review_source_biosample']
                    for r in long_runs), f'Long-read experiment/run mismatch: {field}.')
        require(field in profile_ids and project_id in field_projects[field], f'Seed profile/project missing: {field}.')
        habitat = short_samples[field]['mfd_hab3']
        require(short_samples[field]['mfd_sampletype'] == sample_type, f'Material mismatch: {field}.')
        seed_by_habitat[habitat].append(row['genome_id'])
        selected_rows.append(row | {
            'selection_reason': choices[row['genome_id']]['reason'],
            'mfd_habitat': habitat, 'mfd_assembly': info['ENA_ID'],
            'completeness_checkm2': info['Completeness_CheckM2'],
            'contamination_checkm2': info['Contamination_CheckM2'],
        })
        runs = sorted({acc for bs in field_biosamples[field] for acc in by_biosample[bs]})
        require(runs, f'No Illumina WGS runs for {field}.')
        for acc in runs:
            require(acc in detailed_runs, f'Add an ENA file report for {acc} to config/sources.tsv before downloading reads.')
            run = detailed_runs[acc]
            require(run['sample_accession'] in field_biosamples[field] and run['study_accession'] == 'PRJNA1071982', f'Unexpected source for {acc}.')
            require(run['fastq_ftp'], f'No FASTQ files for {acc}.')
            seed_reads.append({'genome_id': row['genome_id'], 'field_sample': field} | run)
    included, excluded = [], []
    for field, meta in sorted(short_samples.items()):
        habitat = meta['mfd_hab3']
        if project_id not in field_projects[field] or meta['mfd_sampletype'] != sample_type or habitat not in seed_by_habitat:
            continue
        biosamples = sorted(bs for bs in field_biosamples[field] if by_biosample[bs])
        runs = sorted({acc for bs in biosamples for acc in by_biosample[bs]})
        reasons = []
        if field not in profile_ids:
            reasons.append('No published community-profile column')
        if not runs:
            reasons.append('No linked Illumina WGS metagenomic run')
        record = {
            'field_sample': field, 'project_id': project_id, 'sample_type': sample_type,
            'habitat': habitat, 'latitude': meta['latitude'], 'longitude': meta['longitude'],
            'seed_genome_ids': ';'.join(seed_by_habitat[habitat]),
            'biosamples': ';'.join(biosamples), 'run_accessions': ';'.join(runs),
            'profile_present': 'yes' if field in profile_ids else 'no',
            'bgc_status': 'not_tested', 'exclusion_reason': '; '.join(reasons),
        }
        (excluded if reasons else included).append(record)
    require(included and seed_reads, 'No usable cohort.')
    rejected_mags = [row | {'selection_reason': choices[key]['reason']} for key, row in mags.items() if choices[key]['decision'] == 'exclude']
    out = ROOT / 'data/03_cohort_selection'
    write_table(out / 'selected_mags.tsv', selected_rows, list(selected_rows[0]))
    write_table(out / 'excluded_mags.tsv', rejected_mags, list(next(iter(mags.values()))) + ['selection_reason'])
    write_table(out / 'samples.tsv', included, list(included[0]))
    write_table(out / 'excluded_samples.tsv', excluded, list(included[0]))
    write_table(out / 'seed_reads.tsv', seed_reads, list(seed_reads[0]))
    size = sum(int(n) for row in seed_reads for n in row['fastq_bytes'].split(';'))
    print(f'03: {len(selected_rows)} selected MAGs; {len(included)} potential samples; {len(excluded)} samples excluded; seed FASTQ {size / 1e9:.3f} GB (not downloaded).')


if __name__ == '__main__':
    main()
