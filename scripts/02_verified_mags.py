"""Apply curated source review; do not infer MAG status from database name."""

from common import ROOT, read_table, require, source_registry, stage_sources, unique_by, write_table


def main():
    candidates = unique_by(read_table(ROOT / 'data/01_candidates/candidates.tsv'), 'genome_id')
    review_path = ROOT / 'decisions/02_genome_review.tsv'
    require(review_path.exists(), 'STOP: fill decisions/02_genome_review.tsv from primary metadata first.')
    reviews = unique_by(read_table(review_path), 'genome_id')
    require(candidates.keys() == reviews.keys(), 'STOP: each candidate needs exactly one source review; remove stale reviews.')
    registry = source_registry()
    for row in reviews.values():
        require(row['reviewed_type'] in {'MAG', 'Isolate'} and row['reason'] and row['reviewed_on'], f'STOP: incomplete review for {row["genome_id"]}.')
        refs = row['evidence_sources'].split(';')
        require(all(ref in registry and registry[ref]['stage'] == '02' for ref in refs), f'Missing stage 02 evidence for {row["genome_id"]}.')
    stage_sources('02', registry)
    mags, isolates = [], []
    for key, original in candidates.items():
        merged = original | {f'review_{k}': v for k, v in reviews[key].items() if k != 'genome_id'}
        (mags if reviews[key]['reviewed_type'] == 'MAG' else isolates).append(merged)
    fields = list(next(iter(candidates.values()))) + [f'review_{k}' for k in next(iter(reviews.values())) if k != 'genome_id']
    out = ROOT / 'data/02_verified_mags'
    write_table(out / 'mags.tsv', mags, fields)
    write_table(out / 'excluded_isolates.tsv', isolates, fields)
    print(f'02: {len(mags)} reviewed MAGs; {len(isolates)} isolates excluded. Classification comes from the recorded metadata review.')


if __name__ == '__main__':
    main()
