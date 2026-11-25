"""Screen for lariocidin-like cyclases and their genomic context in assembled contigs."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import ExitStack
from dataclasses import dataclass
import fcntl
import gzip
from importlib import import_module
import json
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

from Bio.Seq import Seq

from common import ROOT, read_table, require, sha256, write_table
from recover_fastq import recover, TransferError


ASSEMBLIES = import_module('07_search_contigs')
INPUTS = ROOT / 'data/08_hmm_search'
FAMILIES = {'lariocidin_canonical': 'canonical', 'lariocidin_noncanonical': 'noncanonical'}
GIB = 1024 ** 3
HIT_FIELDS = ('contig', 'protein', 'gene_start', 'gene_end', 'strand', 'partial_cds', 'profile',
              'score_bits', 'evalue', 'model_coverage', 'status', 'precursor', 'precursor_start',
              'precursor_end', 'precursor_identity', 'b1', 'b2', 'nt_reference')


@dataclass(frozen=True)
class Gene:
    contig: str
    start: int
    end: int
    strand: int
    partial: bool = False


def is_gzip(path):
    with path.open('rb') as stream:
        return stream.read(2) == b'\x1f\x8b'


def run_prodigal(assembly, proteins):
    command = ['prodigal', '-p', 'meta', '-q', '-a', proteins, '-o', '/dev/null']
    if is_gzip(assembly):
        with subprocess.Popen(['gzip', '-dc', assembly], stdout=subprocess.PIPE) as stream:
            try:
                subprocess.run(command, stdin=stream.stdout, check=True)
            finally:
                stream.stdout.close()
            if stream.wait():
                raise ValueError(f'Could not decompress {assembly}')
    else:
        subprocess.run([*command, '-i', assembly], check=True)


def split_assembly(assembly, shards):
    """Distribute complete contigs among independent gzip inputs."""
    opener = gzip.open(assembly, 'rb') if is_gzip(assembly) else assembly.open('rb')
    count = 0
    with opener as source, ExitStack() as files:
        destinations = [files.enter_context(gzip.open(shard, 'wb', compresslevel=1)) for shard in shards]
        target = None
        for line in source:
            if line.startswith(b'>'):
                target = destinations[count % len(destinations)]
                count += 1
            if target is None:
                if not line.strip():
                    continue
                raise ValueError(f'Expected FASTA header in {assembly}')
            target.write(line)
    return shards[:min(count, len(shards))]


def predict_proteins(assembly, proteins, workers=1):
    if workers == 1:
        run_prodigal(assembly, proteins)
    else:
        with TemporaryDirectory(prefix='prodigal-', dir=proteins.parent) as scratch:
            folder = Path(scratch)
            shards = split_assembly(assembly, [folder / f'{i}.fna.gz' for i in range(workers)])
            outputs = [shard.with_suffix('.faa') for shard in shards]
            with ThreadPoolExecutor(max_workers=workers) as pool:
                for _ in pool.map(run_prodigal, shards, outputs):
                    pass
            with proteins.open('wb') as result:
                for part in outputs:
                    with part.open('rb') as source:
                        shutil.copyfileobj(source, result)
    if not proteins.exists() or not proteins.stat().st_size:
        raise ValueError(f'No proteins predicted from {assembly}')


def search_hmms(models, proteins, output, threads, *thresholds):
    subprocess.run(['hmmsearch', '--cpu', str(threads), '--seed', '42', '--noali',
                    '-o', '/dev/null', '--domtblout', output, *thresholds, models, proteins], check=True)


def domain_rows(path):
    with path.open() as stream:
        for line in stream:
            if not line.startswith('#') and line.strip():
                yield line.split()


def profile_hits(path, protocol):
    scores, positions = {}, defaultdict(set)
    for row in domain_rows(path):
        key = row[0], FAMILIES[row[3]]
        scores[key] = float(row[7]), float(row[6]), int(row[5])
        positions[key].update(range(int(row[15]), int(row[16]) + 1))
    hits = {}
    for key, (bits, evalue, length) in scores.items():
        coverage = len(positions[key]) / length
        hits[key] = dict(score_bits=bits, evalue=evalue, model_coverage=coverage,
                         strong=bits >= protocol['strong_C_sequence_bits']
                         and coverage >= protocol['strong_C_model_coverage'])
    return hits


def fasta_records(stream):
    header, chunks = '', []
    for line in stream:
        if line.startswith('>'):
            if header:
                yield header, ''.join(chunks)
            header, chunks = line[1:].strip(), []
        elif header:
            chunks.append(line.strip())
    if header:
        yield header, ''.join(chunks)


def gene_header(header):
    protein, start, end, strand, attributes = header.split(' # ', 4)
    contig = protein.rsplit('_', 1)[0]
    partial = 'partial=00' not in attributes
    return protein, Gene(contig, int(start) - 1, int(end), int(strand), partial)


def coordinates(proteins, ids):
    genes = {}
    if ids:
        with proteins.open() as stream:
            for line in stream:
                if line.startswith('>') and line[1:].split(maxsplit=1)[0] in ids:
                    protein, gene = gene_header(line[1:].strip())
                    genes[protein] = gene
    if genes.keys() != ids:
        raise ValueError('HMMER identifiers differ from the predicted proteins')
    return genes


def neighborhood_proteins(proteins, anchors, flank, output):
    by_contig, neighbors, genes = defaultdict(list), defaultdict(list), {}
    for protein, gene in anchors.items():
        by_contig[gene.contig].append((protein, gene))
    with proteins.open() as source, output.open('w') as target:
        for header, sequence in fasta_records(source):
            raw_id = header.split(maxsplit=1)[0]
            if raw_id.rsplit('_', 1)[0] not in by_contig:
                continue
            protein, gene = gene_header(header)
            near = [key for key, anchor in by_contig[gene.contig]
                    if key != protein and gene.start < anchor.end + flank and gene.end > anchor.start - flank]
            if near:
                target.write(f'>{protein}\n{sequence.rstrip("*")}\n')
                genes[protein] = gene
                for anchor in near:
                    neighbors[anchor].append(protein)
    return neighbors, genes


def windows(assembly, anchors, flank):
    wanted = defaultdict(list)
    for protein, gene in anchors.items():
        wanted[gene.contig].append((protein, gene))
    opener = gzip.open(assembly, 'rt') if is_gzip(assembly) else assembly.open()
    with opener as stream:
        entries, chunks = (), []
        for line in stream:
            if line.startswith('>'):
                if entries:
                    yield from slices(entries, chunks, flank)
                entries = wanted.pop(line[1:].split(maxsplit=1)[0], ())
                chunks = []
                if not entries and not wanted:
                    break
            elif entries:
                chunks.append(line.strip())
        if entries:
            yield from slices(entries, chunks, flank)
    if wanted:
        raise ValueError(f'Predicted contig IDs missing from FASTA: {list(wanted)[:4]}')


def slices(entries, chunks, flank):
    contig = ''.join(chunks).upper()
    for protein, gene in entries:
        offset = max(0, gene.start - flank)
        yield protein, offset, contig[offset:gene.end + flank]


def short_orfs(dna, offset, direction):
    """Scan complete 20–100 aa ORFs with the starts used in project 1."""
    oriented = dna if direction == 1 else str(Seq(dna).reverse_complement())
    for frame in range(3):
        previous = frame - 3
        for stop in range(frame, len(oriented) - 2, 3):
            if oriented[stop:stop + 3] not in ('TAA', 'TAG', 'TGA'):
                continue
            for start in range(max(previous + 3, stop - 300), stop - 59, 3):
                if oriented[start:start + 3] not in ('ATG', 'GTG', 'TTG'):
                    continue
                peptide = 'M' + str(Seq(oriented[start:stop]).translate(table=11))[1:]
                if 'X' in peptide:
                    continue
                left, right = ((start, stop + 3) if direction == 1
                               else (len(dna) - stop - 3, len(dna) - start))
                yield offset + left, offset + right, peptide
            previous = stop


def blast_matches(proteins, reference, report, evalue, short=False):
    mode = ['-task', 'blastp-short', '-seg', 'no'] if short else []
    subprocess.run(['blastp', *mode, '-query', proteins, '-subject', reference, '-evalue', str(evalue),
                    '-outfmt', '6 qseqid sseqid pident length qlen slen bitscore qstart qend sstart send',
                    '-out', report], check=True)
    with report.open() as stream:
        for line in stream:
            query, target, identity, length, qlen, slen, bits, qs, qe, ss, se = line.split()
            qcov = 100 * (int(qe) - int(qs) + 1) / int(qlen)
            scov = 100 * (int(se) - int(ss) + 1) / int(slen)
            yield query, target, float(identity), int(length), float(bits), qcov, scov


def reference_labels(fasta):
    with fasta.open() as stream:
        return {header.split()[0]: header.split()[1].split(',') for header, _ in fasta_records(stream)}


def precursor_hits(assembly, anchors, genes, nearby, protocol, work):
    query = work / 'small_orfs.faa'
    orfs = {}
    flank = protocol['context_flank_bp']
    with query.open('w') as stream:
        for anchor, offset, dna in windows(assembly, anchors, flank):
            cyclase = anchors[anchor]
            for start, end, peptide in short_orfs(dna, offset, cyclase.strand):
                overlap = max(0, min(end, cyclase.end) - max(start, cyclase.start))
                if overlap not in (0, 1, 4):
                    continue
                if any(start < genes[key].end and end > genes[key].start and genes[key].end - genes[key].start > 600
                       for key in nearby.get(anchor, ())):
                    continue
                key = f'orf{len(orfs)}'
                orfs[key] = anchor, start, end
                stream.write(f'>{key}\n{peptide}\n')
    matches = defaultdict(list)
    if not orfs:
        return matches
    references = INPUTS / 'precursors.faa'
    families = reference_labels(references)
    hits = blast_matches(query, references, work / 'precursors.tsv',
                         protocol['precursor_blast_evalue_reporting'], short=True)
    for query_id, ref, identity, aligned, bits, qcov, scov in hits:
        if (identity < protocol['precursor_min_identity_percent']
                or aligned < protocol['precursor_min_alignment_aa']
                or qcov < protocol['precursor_min_query_coverage_percent']
                or scov < protocol['precursor_min_subject_coverage_percent']):
            continue
        anchor, start, end = orfs[query_id]
        for family in families[ref]:
            matches[anchor, family].append((bits, ref, start, end, identity))
    return matches


def processing_evidence(query, protocol, work, threads):
    roles = defaultdict(set)
    domains = work / 'neighbor.domtbl'
    search_hmms(INPUTS / 'processing.hmm', query, domains, threads, '--cut_ga')
    for row in domain_rows(domains):
        roles[row[0]].add({'PqqD': 'B1', 'Transglut_core3': 'B2'}[row[3]])
    fused = {p for p, evidence in roles.items() if {'B1', 'B2'} <= evidence}
    references = INPUTS / 'processing_references.faa'
    labels = reference_labels(references)
    hits = blast_matches(query, references, work / 'processing.tsv', protocol['role_blast_max_evalue'])
    for protein, ref, identity, _, _, qcov, scov in hits:
        if (identity >= protocol['role_min_identity_percent']
                and qcov >= protocol['role_min_query_coverage_percent']
                and scov >= protocol['role_min_subject_coverage_percent']):
            roles[protein].update(labels[ref])
    return roles, fused


def evaluate_context(assembly, proteins, hits, genes, protocol, work, threads):
    strong = {key: genes[key] for key, family in hits if hits[key, family]['strong']}
    if not strong:
        return {}
    query = work / 'neighbors.faa'
    nearby, neighbors = neighborhood_proteins(proteins, strong, protocol['context_flank_bp'], query)
    roles, fused = processing_evidence(query, protocol, work, threads) if neighbors else (defaultdict(set), set())
    precursors = precursor_hits(assembly, strong, neighbors, nearby, protocol, work)
    contexts = {}
    for key, gene in strong.items():
        for family in FAMILIES.values():
            candidates = []
            for bits, ref, start, end, identity in precursors.get((key, family), ()):
                boundary = sorted((start, gene.start))
                between = [p for p in nearby.get(key, ()) if neighbors[p].strand == gene.strand
                           and boundary[0] < neighbors[p].start < boundary[1]]
                b1, b2 = next(((x, y) for x in between if 'B1' in roles[x]
                               for y in between if 'B2' in roles[y] and (x != y or x in fused)), ('', ''))
                supported = not gene.partial and (family == 'noncanonical' or bool(b1 and b2))
                candidates.append((supported, bits, dict(precursor=ref, precursor_start=start,
                                   precursor_end=end, precursor_identity=identity, b1=b1, b2=b2,
                                   status='context_supported' if supported else 'precursor_supported')))
            if candidates:
                contexts[key, family] = max(candidates, key=lambda row: row[:2])[2]
    return contexts


def analyse_sample(field, spec, work, protocol, threads, reserve):
    target = work / f'{field}.json'
    cached = work / 'assemblies' / f'{field}.fasta.gz'
    if target.exists():
        cached.unlink(missing_ok=True)
        return
    assembly = Path(spec['path']) if 'path' in spec else cached
    if 'path' not in spec:
        if shutil.disk_usage(work).free < reserve + int(spec['bytes']):
            raise ValueError(f'{field}: insufficient scratch space for input')
        recover(spec, cached, http=True)
    print(f'{field}: predicting proteins and searching both profiles', flush=True)
    with TemporaryDirectory(prefix=f'{field}-', dir=work) as sandbox:
        folder = Path(sandbox)
        proteins = folder / 'proteins.faa'
        predict_proteins(assembly, proteins, threads)
        domains = folder / 'cyclases.domtbl'
        search_hmms(INPUTS / 'cyclases.hmm', proteins, domains, threads,
                    '-T', str(protocol['nomination_sequence_bits']),
                    '--domT', str(protocol['nomination_domain_bits']))
        hits = profile_hits(domains, protocol)
        genes = coordinates(proteins, {key for key, _ in hits})
        contexts = evaluate_context(assembly, proteins, hits, genes, protocol, folder, threads)
        rows = []
        for (key, family), metrics in sorted(hits.items()):
            gene = genes[key]
            strong = metrics.pop('strong')
            row = dict(contig=gene.contig, protein=key, gene_start=gene.start, gene_end=gene.end,
                       strand=gene.strand, partial_cds=gene.partial, profile=family, **metrics,
                       status='cyclase_only' if strong else 'review')
            if strong:
                row.update(contexts.get((key, family), {}))
            rows.append(row)
        temporary = target.with_suffix('.json.part')
        temporary.write_text(json.dumps(rows) + '\n')
        temporary.replace(target)
    cached.unlink(missing_ok=True)
    print(f'{field}: {len(rows)} profile matches, {sum(r["status"] == "context_supported" for r in rows)} with candidate context', flush=True)


def read_nucleotide_loci(path):
    checked, loci = set(), defaultdict(list)
    if path is not None:
        for row in read_table(path):
            if row['status'] != 'unprocessed':
                checked.add(row['field_sample'])
            if row['status'] == 'recovered':
                loci[row['field_sample'], row['contig']].append(
                    (int(row['contig_start']), int(row['contig_end']), row['reference']))
    return checked, loci


def unique_genes(rows, *statuses):
    return {r['protein'] for r in rows if r['status'] in statuses}


def write_report(output, work, samples, configuration, comparison):
    checked, loci = read_nucleotide_loci(comparison)
    all_hits, summary = [], []
    for field, spec in samples.items():
        result = work / f'{field}.json'
        base = dict(field_sample=field, habitat=spec['habitat'], assembly=spec['assembly'])
        if not result.exists():
            summary.append(base | {'status': 'unprocessed'})
            continue
        rows = json.loads(result.read_text())
        for row in rows:
            reference = [name for start, end, name in loci[field, row['contig']]
                         if 2 * max(0, min(end, row['gene_end']) - max(start, row['gene_start']))
                         >= row['gene_end'] - row['gene_start']]
            row['nt_reference'] = ';'.join(sorted(set(reference)))
        supported = unique_genes(rows, 'context_supported')
        new = {r['protein'] for r in rows if r['protein'] in supported}
        new -= {r['protein'] for r in rows if r['nt_reference']}
        summary.append(base | dict(status='analysed',
                                   cyclase_matches=len({r['protein'] for r in rows}),
                                   strong_cyclases=len(unique_genes(rows, 'cyclase_only', 'precursor_supported', 'context_supported')),
                                   context_supported=len(supported),
                                   additional_vs_nt=len(new) if field in checked else ''))
        all_hits.extend(base | row for row in rows)
    group_rows = []
    for habitat in dict.fromkeys(row['habitat'] for row in summary):
        group = [row for row in summary if row['habitat'] == habitat]
        done = [row for row in group if row['status'] == 'analysed']
        group_rows.append(dict(habitat=habitat, total=len(group), analysed=len(done),
                               with_strong_cyclase=sum(row['strong_cyclases'] > 0 for row in done),
                               with_context_candidate=sum(row['context_supported'] > 0 for row in done),
                               with_nt_comparison=sum(row['additional_vs_nt'] != '' for row in done),
                               with_additional_candidate=sum(row['additional_vs_nt'] != '' and
                                                             row['additional_vs_nt'] > 0 for row in done)))
    incomplete = any(row['status'] == 'unprocessed' for row in summary)
    output = output / 'partial' if incomplete else output
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as staging:
        folder = Path(staging)
        write_table(folder / 'cyclases.tsv', all_hits, ('field_sample', 'habitat', 'assembly', *HIT_FIELDS))
        write_table(folder / 'samples.tsv', summary, ('field_sample', 'habitat', 'assembly', 'status',
                    'cyclase_matches', 'strong_cyclases', 'context_supported', 'additional_vs_nt'))
        write_table(folder / 'habitats.tsv', group_rows, list(group_rows[0]))
        methods = configuration | dict(incomplete=incomplete,
                                      nucleotide_comparison_sha256=sha256(comparison) if comparison else None)
        (folder / 'methods.json').write_text(json.dumps(methods, indent=2) + '\n')
        for path in folder.iterdir():
            path.replace(output / path.name)
    print(f'{sum(row["analysed"] for row in group_rows)}/{len(samples)} assemblies reported in {output}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work-dir', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--assemblies', type=Path, help='Local assembly TSV, same format as stage 7')
    parser.add_argument('--nucleotide-measurements', type=Path, help='Optional stage 7 measurements.tsv')
    parser.add_argument('--jobs', type=int, default=1)
    parser.add_argument('--threads', type=int, default=2)
    parser.add_argument('--min-free-gib', type=int, default=0)
    parser.add_argument('--sample', action='append')
    args = parser.parse_args()
    require(args.jobs >= 1 and args.threads >= 1 and args.min_free_gib >= 0,
            'Worker and thread counts must be positive and reserve cannot be negative.')
    manifest = json.loads((INPUTS / 'manifest.json').read_text())
    for name, entry in manifest['files'].items():
        require(sha256(INPUTS / name) == entry['sha256'], f'HMM snapshot checksum mismatch: {name}')
    if args.nucleotide_measurements:
        require(args.nucleotide_measurements.is_file(), f'Missing {args.nucleotide_measurements}')
    samples = ASSEMBLIES.local_assemblies(args.assemblies) if args.assemblies else ASSEMBLIES.study_assemblies()
    require(samples and all(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*', name) for name in samples),
            'Assembly sample IDs must be nonempty and use letters, numerals, hyphens or underscores.')
    selected = set(args.sample or samples)
    require(selected <= samples.keys(), f'Unknown samples: {sorted(selected - samples.keys())}')
    config = dict(assemblies=samples, model_snapshot_sha256=sha256(INPUTS / 'manifest.json'),
                  code_sha256=sha256(Path(__file__)), protocol=manifest['protocol'],
                  prodigal=subprocess.check_output(['prodigal', '-v'], stderr=subprocess.STDOUT, text=True).strip(),
                  hmmer=subprocess.check_output(['hmmsearch', '-h'], text=True).splitlines()[1],
                  blast=subprocess.check_output(['blastp', '-version'], text=True).splitlines()[0],
                  coordinates='0-based half-open on each contig', translation_table=11,
                  production_evidence='sequence only')
    work = args.work_dir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    with (work / 'run.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            parser.error(f'Analysis already running in {work}')
        signature = work / 'configuration.json'
        if signature.exists():
            require(json.loads(signature.read_text()) == config,
                    f'Inputs or method changed. Choose a new work directory instead of {work}.')
        else:
            temporary = signature.with_suffix('.json.part')
            temporary.write_text(json.dumps(config, indent=2) + '\n')
            temporary.replace(signature)
        failed = []
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            pending = {pool.submit(analyse_sample, field, samples[field], work, manifest['protocol'],
                                   args.threads, args.min_free_gib * GIB): field
                       for field in samples if field in selected}
            for future in as_completed(pending):
                try:
                    future.result()
                except (OSError, ValueError, TransferError, subprocess.CalledProcessError) as error:
                    field = pending[future]
                    failed.append(field)
                    print(f'{field}: {error}', flush=True)
        write_report(args.output_dir, work, samples, config, args.nucleotide_measurements)
    require(not failed, 'Unfinished assemblies: ' + ', '.join(sorted(failed)) + '. Resume with the same work directory.')


if __name__ == '__main__':
    main()
