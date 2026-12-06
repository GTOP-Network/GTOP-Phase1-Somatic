#!/usr/bin/env python3
"""HPRC canonical 31-mer filtering, adapted from the 192 server's 07 pipeline."""
import argparse
from array import array
from bisect import bisect_right
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import importlib.util
import json
import math
from pathlib import Path
import random
import shutil
import struct
import subprocess
import sys
import tempfile

from pysam import FastaFile

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location('hprc_statistics', HERE/'02.5_hprc_statistics.py')
statistics = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(statistics)
COMPLEMENT = str.maketrans('ACGT', 'TGCA')
DNA = frozenset('ACGT')
FLIP_POLICY = 'DSA_SNV_only; ALT_fraction>=0.5 and REF_fraction<0.1; indels_never_flip'
REGIONS = ('satellite', 'segdup', 'repeat')


# ---- 1. Candidate tables, exclusive region classes and native allele contexts ----
def read_rows(path):
    with Path(path).open() as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        return list(reader.fieldnames or []), list(reader)


def write_rows(path, header, rows):
    path = Path(path)
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, 'NA') for key in header})
    path.chmod(0o755)


def write_json(path, value):
    path = Path(path)
    path.write_text(json.dumps(value, indent=2) + '\n')
    path.chmod(0o755)


def file_state(path):
    path = Path(path).resolve(strict=True)
    return dict(path=str(path), size=path.stat().st_size)


class RegionIndex:
    def __init__(self, paths):
        self.regions = defaultdict(list)
        for path in paths:
            with open(path) as handle:
                for line in handle:
                    if not line.strip() or line.startswith(('#', 'track ', 'browser ')):
                        continue
                    fields = line.rstrip('\n').split('\t')
                    try:
                        start, end = int(fields[1]), int(fields[2])
                    except (ValueError, IndexError):
                        if fields[0].lower() in ('chrom', 'chromosome', 'contig'):
                            continue
                        raise ValueError(f'Invalid BED record in {path}: {line.strip()}')
                    if start < 0 or end <= start:
                        raise ValueError(f'Invalid BED interval: {path}: {start}-{end}')
                    self.regions[fields[0]].append((start, end, fields[3] if len(fields)>3 else 'region'))
        self.starts, self.max_ends = {}, {}
        for chrom, regions in self.regions.items():
            regions.sort()
            self.starts[chrom] = [r[0] for r in regions]
            end = 0; maxima = []
            for _, right, _ in regions:
                end = max(end, right); maxima.append(end)
            self.max_ends[chrom] = maxima

    def annotations(self, chrom, position):
        point = int(position)-1
        regions = self.regions.get(chrom, [])
        index = bisect_right(self.starts.get(chrom, []), point)-1
        found = set()
        while index >= 0 and self.max_ends[chrom][index] > point:
            left, right, label = regions[index]
            if left <= point < right:
                found.add(label)
            index -= 1
        return found


def canonical(sequence):
    return min(sequence, sequence.translate(COMPLEMENT)[::-1])


def allele_kmers(row, fasta, alleles=('ref', 'alt')):
    if len(row['ref']) != len(row['alt']):
        return indel_kmers(row, fasta, alleles)
    if any(row[a] not in ('A', 'C', 'G', 'T') for a in ('ref', 'alt')) or row['ref'] == row['alt']:
        raise ValueError('HPRC input requires biallelic SNVs')
    position = int(row['pos']) - 1
    length = fasta.get_reference_length(row['chrom'])
    boundary = position < 30 or position+31 > length
    flank = fasta.fetch(row['chrom'], position if boundary else position-30,
                        position+1 if boundary else position+31).upper()
    center = flank if boundary else flank[30]
    if center not in (row['ref'], row['alt']):
        raise ValueError('REF/ALT do not match the DSA at ' + row['variant_id'])
    if boundary or set(flank)-DNA:
        return None
    result = {'ref': [], 'alt': []}
    for offset in (0, 15, 30):
        sequence = flank[30-offset:61-offset]
        for allele in alleles:
            result[allele].append(canonical(sequence[:offset] + row[allele] + sequence[offset+1:]))
    return result


def indel_kmers(row, fasta, alleles=('ref', 'alt')):
    """User rule: first base at 1/16, last base at 31, for complete REF/ALT."""
    if any(not row[a] or set(row[a])-DNA for a in ('ref','alt')):
        raise ValueError('Indels require nonempty biallelic ACGT REF/ALT')
    chrom, position = row['chrom'], int(row['pos'])-1
    length = fasta.get_reference_length(chrom)
    ref_end = position+len(row['ref'])
    if (position < 0 or ref_end > length
            or fasta.fetch(chrom, position, ref_end).upper() != row['ref']):
        raise ValueError('Indel REF does not match the candidate FASTA at '+row['variant_id'])
    if position < 30 or ref_end+30 > length:
        row['hprc_context_reason'] = 'contig_boundary'
        return None
    left = fasta.fetch(chrom, position-30, position).upper()
    right = fasta.fetch(chrom, ref_end, ref_end+30).upper()
    if set(left+right)-DNA:
        row['hprc_context_reason'] = 'ambiguous_flank'
        return None
    result = {'ref': [], 'alt': []}
    for allele in alleles:
        sequence = left+row[allele]+right
        # Allele begins at zero-based 30 and ends at 30+length-1.
        starts = (30, 15, len(row[allele])-1)
        result[allele] = [canonical(sequence[start:start+31]) for start in starts]
    row['hprc_context_reason'] = 'ok'
    return result


def merge_intervals(intervals):
    result = []
    for left, right in sorted(intervals):
        if result and left <= result[-1][1]:
            result[-1] = result[-1][0], max(right, result[-1][1])
        else:
            result.append((left, right))
    return result


def subtract_intervals(intervals, masks):
    result, index = [], 0
    for left, right in intervals:
        while index < len(masks) and masks[index][1] <= left:
            index += 1
        cursor, j = left, index
        while j < len(masks) and masks[j][0] < right:
            if masks[j][0] > cursor:
                result.append((cursor, min(masks[j][0], right)))
            cursor = max(cursor, masks[j][1]); j += 1
        if cursor < right:
            result.append((cursor, right))
    return result


def control_sequences(index, previous, fasta, number, seed):
    intervals, cumulative, total = [], [], 0
    for chrom, entries in sorted(index.regions.items()):
        if chrom not in fasta.references:
            raise ValueError('Repeat BED contig missing from DSA: ' + chrom)
        merged = merge_intervals([(left, right) for left, right, _ in entries])
        masks = merge_intervals([(left, right) for prior in previous
                                 for left, right, _ in prior.regions.get(chrom, [])])
        for left, right in subtract_intervals(merged, masks):
            if right > fasta.get_reference_length(chrom):
                raise ValueError('Repeat BED interval outside DSA')
            if right-left >= 31:
                total += right-left-30
                intervals.append((chrom, left)); cumulative.append(total)
    if not total:
        raise ValueError('No complete 31-mer positions for a tested repeat class')
    rng, sequences = random.Random(seed), []
    attempts = 0
    while len(sequences) < number and attempts < number*100:
        attempts += 1
        selected = rng.randrange(total)
        i = bisect_right(cumulative, selected)
        chrom, left = intervals[i]
        start = left + selected - (cumulative[i-1] if i else 0)
        sequence = fasta.fetch(chrom, start, start+31).upper()
        if not set(sequence) - set('ACGT'):
            sequences.append(canonical(sequence))
    if len(sequences) != number:
        raise ValueError('Cannot sample enough ACGT-only repeat controls')
    return sequences


def database_records(source):
    source = Path(source)
    tables = sorted(source.glob('assemblies/*/assembly.tsv')) if source.is_dir() else [source]
    records = []
    identities = set()
    for table in tables:
        with open(table, newline='') as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                if not {'donor', 'haplotype', 'database'} <= set(row):
                    raise ValueError('HPRC list needs donor,haplotype,database columns')
                identity = row['donor'], row['haplotype']
                if identity in identities:
                    raise ValueError('Repeated HPRC donor-haplotype: ' + str(identity))
                identities.add(identity)
                database = Path(row['database'])
                if not database.is_absolute():
                    database = table.parent / database
                records.append(dict(row, database=str(database)))
    if not records:
        raise ValueError('No HPRC databases found')
    with ThreadPoolExecutor(max_workers=16) as pool:
        paths=list(pool.map(lambda row:str(Path(row['database']).resolve()),records))
    for row,path in zip(records,paths):row['database']=path
    return records


def database_manifest(database, jellyfish='jellyfish'):
    # Read only the Jellyfish header; never hash a multi-GB database.
    result = subprocess.run([jellyfish, 'info', '-j', database],
                            text=True, capture_output=True, check=True)
    document = json.loads(result.stdout)
    if document.get('key_len') != 62 or document.get('canonical') is not True:
        raise ValueError(f'{database}: canonical 31-mer Jellyfish database required')
    return document


# ---- 2. Shared-map threaded query of each haplotype database ----
def query_counts(args, database, query_file, sequences, temporary):
    output = temporary / 'counts.bin'
    subprocess.run([
        args.query_binary, database, str(query_file), str(output), str(args.threads)
    ], check=True)
    if output.stat().st_size != 16 + 8 * len(sequences):
        raise ValueError('Incomplete HPRC query count vector')
    with output.open('rb') as handle:
        if handle.read(8) != b'HPRCQ001' or struct.unpack('<Q', handle.read(8))[0] != len(sequences):
            raise ValueError('HPRC query header/count mismatch')
        values = array('Q')
        values.fromfile(handle, len(sequences))
    if sys.byteorder != 'little':
        values.byteswap()
    return dict(zip(sequences, values))


# ---- 3. ALT-only decisions, DSA SNV flipping and empirical P values ----
def apply_filter(args, header, rows, variants, controls, sums, dsa, databases, control_reference=None):
    names = ['satellite', 'segdup', 'repeat']
    pc = args.pseudocount
    reference = getattr(args, 'reference', 'DSA')
    if reference not in ('DSA','CHM13','GRCh38'):
        raise ValueError('Unknown candidate reference')
    control_reference = dsa if control_reference is None else control_reference
    distributions = {name: sorted(math.log2((sums[k]+pc)/(control_reference[k]+pc)) for k in values)
                     for name, values in controls.items()}
    pending_tests, empirical_rows = [], []

    def annotate(row, context):
        row.update(hprc_min_count=str(context['count']), hprc_selected_kmer=context['kmer'],
                   hprc_selected_allele='alt', hprc_selected_dsa_count=str(context['donor_count']),
                   hprc_log2_fold=str(context['fold']))
        if len(row['ref']) != len(row['alt']):
            row['hprc_selected_context_index'] = str(context['position'])
        else:
            row['hprc_selected_snv_position'] = str(context['position'])

    for row in rows:
        variant = variants[row['variant_id']]
        is_indel = len(row['ref']) != len(row['alt'])
        row.update(hprc_status='FAIL_context', hprc_empirical_p='NA', hprc_empirical_q='NA',
                   hprc_ref_fraction='NA', hprc_alt_fraction='NA',
                   hprc_ref_min_count='NA', hprc_alt_min_count='NA', hprc_min_count='NA',
                   hprc_selected_kmer='NA', hprc_selected_allele='NA', hprc_selected_snv_position='NA',
                   hprc_selected_dsa_count='NA', hprc_log2_fold='NA',
                   hprc_selection_rule='minimum_empirical_p_across_effective_ALT_contexts',
                   hprc_region=variant['region'], hprc_haplotypes=str(len(databases)),
                   hprc_requires_postflip_gnomad='False', flipped_alleles='False',
                   hprc_context_p_values='NA', hprc_context_log2_folds='NA')
        if not variant['kmers']:
            continue
        alt_fraction = variant['alt_haps']/len(databases)
        if reference == 'DSA':
            ref_fraction = variant['ref_haps']/len(databases)
            if not is_indel and alt_fraction >= .5 and ref_fraction < .1:
                row.setdefault('original_ref', row['ref'])
                row.setdefault('original_alt', row['alt'])
                row['ref'], row['alt'] = row['alt'], row['ref']
                row['flipped_alleles'] = 'True'
                row['hprc_requires_postflip_gnomad'] = 'True'
                variant['kmers']['ref'], variant['kmers']['alt'] = variant['kmers']['alt'], variant['kmers']['ref']
                ref_fraction, alt_fraction = alt_fraction, ref_fraction
            row['hprc_ref_fraction'] = str(ref_fraction)
        # Public references keep their original REF/ALT. REF is never tested.
        row['hprc_alt_fraction'] = str(alt_fraction)
        if is_indel:
            row['hprc_variant_type'] = 'indel'
            row.setdefault('original_variant_type', row.get('variant_type','NA'))
            row['variant_type'] = 'insertion' if len(row['alt']) > len(row['ref']) else 'deletion'
        contexts = [dict(kmer=kmer, position=position, count=sums[kmer], donor_count=dsa[kmer],
                         fold=math.log2((sums[kmer]+pc)/(dsa[kmer]+pc)))
                    for position, kmer in zip((1,2,3) if is_indel else (1,16,31), variant['kmers']['alt'])]
        if not contexts:
            raise ValueError('No effective ALT contexts')
        row['hprc_alt_min_count'] = str(min(context['count'] for context in contexts))
        row['hprc_context_log2_folds'] = json.dumps([context['fold'] for context in contexts], separators=(',',':'))
        absent = [context for context in contexts if context['count'] == 0]
        if absent:
            annotate(row, min(absent, key=lambda x:(x['fold'],x['kmer'],x['position'])))
            row['hprc_status'] = 'PASS_absent'
        elif variant['region'] == 'unique':
            annotate(row, min(contexts, key=lambda x:(x['fold'],x['kmer'],x['position'])))
            row['hprc_status'] = 'FAIL_unique_recurrent'
        else:
            row['hprc_status'] = 'FAIL_repeat'
            # Calculate each ALT-context p; collapse to one p per variant BEFORE BH.
            pending_tests.extend((row,variant['region'],context) for context in contexts)
    ranks = [bisect_right(distributions[name], context['fold'])
             for _, name, context in pending_tests]
    by_variant = {}
    for (row,name,context), rank in zip(pending_tests,ranks):
        context['p'] = (rank+1)/(len(distributions[name])+1)
        by_variant.setdefault(row['variant_id'], (row, []))[1].append(context)
    for row, contexts in by_variant.values():
        chosen = min(contexts, key=lambda x:(x['p'],x['fold'],x['count'],x['kmer'],x['position']))
        annotate(row, chosen)
        row['hprc_empirical_p'] = str(chosen['p'])
        row['hprc_context_p_values'] = json.dumps([context['p'] for context in contexts], separators=(',',':'))
        empirical_rows.append(row)
    tables = {kind: [row for row in rows if row['variant_class'] == kind]
              for kind in ('SNV', 'INDEL')}
    if reference == 'DSA':
        report = statistics.adjust(
            tables['SNV'], tables['INDEL'], args.donor, reference, args.fdr, args.empirical_p)
    else:
        cutoffs = statistics.dsa_midpoint_cutoffs(args.dsa_anchor['tests'], args.fdr)
        report = statistics.apply_dsa_cutoffs(
            tables['SNV'], tables['INDEL'], args.donor, reference, cutoffs,
            args.fdr, args.empirical_p)
    test_fields = ['donor', 'reference', 'region', 'chrom', 'pos', 'ref', 'alt',
                   'variant_class', 'p', 'q', 'source_rows']
    write_rows(Path(args.output).with_name('joint_tests.tsv'), test_fields, report.pop('tests'))
    summary = dict(
        report, input=len(rows), retained=sum(row['hprc_status'].startswith('PASS') for row in rows),
        donor_excluded=args.donor, haplotypes=len(databases), controls_per_repeat_class=args.controls,
        seed=args.seed, pseudocount=pc, allele_testing='effective_ALT_only',
        flip_policy=FLIP_POLICY, context_failure='reject_and_audit',
        selection_rule='minimum_empirical_p_across_effective_ALT_contexts',
        background=args.background, databases=databases,
        hprc_database_count_before_donor_exclusion=args.expected_haplotypes,
        excluded_indels_gt20bp=args.excluded_indels,
        threshold_reference='DSA', target_reference_bh=reference == 'DSA')
    if reference != 'DSA':
        summary['dsa_anchor'] = args.dsa_anchor['sources']
    write_json(Path(args.output).with_name('summary.json'), summary)
    with open(Path(args.output).with_name('controls.tsv'), 'w') as handle:
        handle.write('region\tkmer\thprc_count\tdsa_count\tlog2_fold\n')
        for name, values in controls.items():
            for k in values:
                count = control_reference[k]
                handle.write(f'{name}\t{k}\t{sums[k]}\t{count}\t{math.log2((sums[k]+pc)/(count+pc))}\n')
    Path(args.output).with_name('controls.tsv').chmod(0o755)
    extras = sorted(({'hprc_status','hprc_region','hprc_empirical_p','hprc_empirical_q'} |
                     {key for row in rows for key in row}) - set(header))
    output_header = header + extras
    write_rows(args.output, output_header, (row for row in rows if row['hprc_status'].startswith('PASS')))
    write_rows(args.audit, output_header, rows)


# ---- 4. Validate the selected reference and same-donor DSA threshold anchor ----
def prepare_candidates(args):
    fields, rows, excluded, identities = [], [], [], set()
    for kind, path in zip(('SNV', 'INDEL'), args.stage1):
        header, candidates = read_rows(path)
        fields.extend(header)
        for row in candidates:
            if row.get('reference', args.reference) != args.reference:
                raise ValueError('Stage1 table contains another reference')
            if statistics.variant_class(row) != kind:
                raise ValueError('Wrong variant class in stage1 table')
            row['variant_id'] = row.get('variant_id') or row['id']
            row['variant_class'] = kind
            row['ref'], row['alt'] = row['ref'].upper(), row['alt'].upper()
            if (row['variant_id'] in identities or statistics.variant_key(row) in identities
                    or int(row['pos']) < 1 or row['ref'] == row['alt']
                    or any(not row[a] or set(row[a]) - DNA for a in ('ref', 'alt'))):
                raise ValueError('Duplicate or invalid native stage1 allele')
            identities.update((row['variant_id'], statistics.variant_key(row)))
            if row.get('gnomad_excluded', 'false').lower() != 'false':
                raise ValueError('HPRC requires passing stage1 candidates')
            row['indel_length_bp'] = str(abs(len(row['alt']) - len(row['ref'])))
            if kind == 'INDEL' and int(row['indel_length_bp']) > 20:
                excluded.append(dict(row, exclusion_reason='indel_length_gt20bp'))
            else:
                rows.append(row)
    fields = list(dict.fromkeys(fields + ['variant_id', 'variant_class', 'indel_length_bp']))
    write_rows(Path(args.output).with_name('excluded.gt20bp.indels.tsv'),
               fields + ['exclusion_reason'], excluded)
    args.excluded_indels = len(excluded)
    return fields, rows


def validate_anchor(args, databases):
    if args.reference == 'DSA':
        return
    if not args.dsa_summary or not args.dsa_tests:
        raise ValueError('Public references require the same donor DSA summary and joint_tests.tsv')
    summary = json.loads(Path(args.dsa_summary).read_text())
    expected = dict(donor_excluded=args.donor, reference='DSA', empirical_p=args.empirical_p,
                    fdr=args.fdr, controls_per_repeat_class=args.controls, seed=args.seed,
                    pseudocount=args.pseudocount, background=args.background)
    if any(summary.get(key) != value for key, value in expected.items()):
        raise ValueError('DSA threshold anchor differs in donor, controls or statistical parameters')
    identity = lambda records: {(r['donor'], r['haplotype'], r['database']) for r in records}
    if identity(summary['databases']) != identity(databases):
        raise ValueError('DSA threshold anchor uses a different HPRC panel')
    _, tests = read_rows(args.dsa_tests)
    if any(row['donor'] != args.donor or row['reference'] != 'DSA' for row in tests):
        raise ValueError('DSA test table belongs to another donor/reference')
    statistics.dsa_midpoint_cutoffs(tests, args.fdr)
    args.dsa_anchor = dict(tests=tests, sources=dict(
        summary=file_state(args.dsa_summary), tests=file_state(args.dsa_tests)))


# ---- 5. Query current candidates and donor-DSA controls, then finalize once ----
def filter_hprc(args):
    all_databases = database_records(args.hprc_databases)
    if len(all_databases) != args.expected_haplotypes:
        raise ValueError('HPRC panel database count differs from --expected-haplotypes')
    databases = [row for row in all_databases if row['donor'] != args.donor]
    if len(databases) < 2:
        raise ValueError('Need at least two HPRC haplotypes after excluding the query donor')
    args.background = dict(
        fasta=file_state(args.control_fasta), database=file_state(args.dsa_db),
        annotations={name: file_state(getattr(args, 'control_' + name + '_bed')) for name in REGIONS})
    if args.reference == 'DSA' and file_state(args.fasta) != args.background['fasta']:
        raise ValueError('DSA candidates and controls must use the same donor FASTA')
    validate_anchor(args, databases)
    for record in databases:
        database_manifest(record['database'], args.jellyfish)
    database_manifest(args.dsa_db, args.jellyfish)
    fields, rows = prepare_candidates(args)
    regions = [RegionIndex([getattr(args, name + '_bed')]) for name in REGIONS]
    control_regions = [RegionIndex([getattr(args, 'control_' + name + '_bed')]) for name in REGIONS]
    variants, sequences, controls = {}, set(), {}
    with FastaFile(args.fasta) as fasta, FastaFile(args.control_fasta) as control_fasta:
        for row in rows:
            region = next((name for name, index in zip(REGIONS, regions)
                           if index.annotations(row['chrom'], row['pos'])), 'unique')
            row.update({name: str(region == name) for name in (*REGIONS, 'unique')})
            kmers = allele_kmers(row, fasta, ('ref', 'alt') if args.reference == 'DSA' else ('alt',))
            variants[row['variant_id']] = dict(region=region, kmers=kmers, ref_haps=0, alt_haps=0)
            if kmers:
                sequences.update(kmers['ref'] + kmers['alt'])
        for i, (name, index) in enumerate(zip(REGIONS, control_regions)):
            if any(v['region'] == name and v['kmers'] for v in variants.values()):
                controls[name] = control_sequences(
                    index, control_regions[:i], control_fasta, args.controls, args.seed + i)
                sequences.update(controls[name])
    sequences = sorted(sequences)
    query_file = Path(args.output).with_name('queries.txt')
    query_file.write_text(''.join(sequence + '\n' for sequence in sequences))
    query_file.chmod(0o755)
    sums = dict.fromkeys(sequences, 0)
    with tempfile.TemporaryDirectory(prefix='hprc-counts-') as temp:
        temporary = Path(temp)
        dsa = query_counts(args, args.dsa_db, query_file, sequences, temporary) if sequences else {}
        for record in databases if sequences else []:
            counts = query_counts(args, record['database'], query_file, sequences, temporary)
            for sequence, value in counts.items():
                sums[sequence] += value
            for variant in variants.values():
                if variant['kmers']:
                    for allele in ('ref', 'alt'):
                        variant[allele + '_haps'] += int(any(counts[k] > 0 for k in variant['kmers'][allele]))
    # Candidate and control denominators both use the same donor's diploid DSA database.
    apply_filter(args, fields, rows, variants, controls, sums, dsa, databases)
    snapshot = Path(args.output).parent / 'code'
    snapshot.mkdir(exist_ok=True)
    snapshot.chmod(0o755)
    for name in ('02_variant_calling_and_filtering.sh', '02.1_snv_filters.py',
                 '02.2_phasing_rules.py', '02.3_sv_filters.py', '02.4_hprc_filters.py',
                 '02.5_hprc_statistics.py', '02.6_hprc_query.cpp'):
        shutil.copy2(HERE / name, snapshot / name)
        (snapshot / name).chmod(0o755)
    write_json(snapshot / 'arguments.json', {key: value for key, value in vars(args).items()
                                           if key != 'dsa_anchor'})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', choices=('DSA', 'CHM13', 'GRCh38'), required=True)
    parser.add_argument('--stage1', nargs=2, required=True, metavar=('SNV_TSV', 'INDEL_TSV'))
    for name in ('donor', 'fasta', 'hprc-databases', 'dsa-db', 'query-binary', 'output', 'audit',
                 'control-fasta', 'satellite-bed', 'segdup-bed', 'repeat-bed',
                 'control-satellite-bed', 'control-segdup-bed', 'control-repeat-bed'):
        parser.add_argument('--' + name, required=True)
    parser.add_argument('--jellyfish', default='jellyfish')
    parser.add_argument('--dsa-summary')
    parser.add_argument('--dsa-tests')
    parser.add_argument('--threads', type=int, default=32)
    parser.add_argument('--expected-haplotypes', type=int, default=464)
    parser.add_argument('--controls', type=int, default=100000)
    parser.add_argument('--seed', type=int, default=20261109)
    parser.add_argument('--pseudocount', type=float, default=1.)
    parser.add_argument('--empirical-p', type=float, default=.1)
    parser.add_argument('--fdr', type=float, default=.05)
    args = parser.parse_args()
    if (not 1 <= args.threads <= 1024 or args.controls < 1 or args.expected_haplotypes < 2
            or not math.isfinite(args.pseudocount) or args.pseudocount <= 0
            or not 0 < args.empirical_p < 1 or not 0 < args.fdr < 1):
        parser.error('Invalid threads, panel size, controls or statistical parameters')
    filter_hprc(args)


if __name__ == '__main__':
    main()
