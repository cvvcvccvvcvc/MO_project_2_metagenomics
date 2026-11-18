"""Select records requiring MAG provenance review, without calling them MAGs yet."""

import json
from common import ROOT, read_table, require, sha256, write_table


def main():
    folder = ROOT / 'data/00_project1_snapshot'
    manifest = json.loads((folder / 'manifest.json').read_text())
    catalogue = folder / manifest['file']
    require(sha256(catalogue) == manifest['sha256'], 'Project 1 snapshot checksum mismatch.')
    rows = read_table(catalogue)
    require(len(rows) == manifest['rows'], 'Project 1 snapshot row count mismatch.')
    selected, excluded = [], []
    for row in rows:
        if row['source_genome_type'] == 'MAG' or row['genome_id'].startswith('MGYG'):
            selected.append(row)
        else:
            excluded.append({
                'genome_id': row['genome_id'], 'locus_id': row['locus_id'], 'source': row['source'],
                'source_genome_type': row['source_genome_type'],
                'reason': 'Outside discovery filter: neither MAG-labelled nor MGnify ID; not a biological proof of isolate status.',
            })
    require(selected, 'No candidates; review the discovery filter.')
    out = ROOT / 'data/01_candidates'
    write_table(out / 'candidates.tsv', selected, list(rows[0]))
    write_table(out / 'excluded.tsv', excluded, ['genome_id', 'locus_id', 'source', 'source_genome_type', 'reason'])
    print(f'01: {len(rows)} catalogue rows → {len(selected)} candidates; {len(excluded)} outside filter.')


if __name__ == '__main__':
    main()
