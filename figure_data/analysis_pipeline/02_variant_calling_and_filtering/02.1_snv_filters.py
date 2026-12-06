#!/usr/bin/env python3
"""Method-display SNV/indel calling filters; complex mapping/read evidence is input."""
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal
import importlib.util
import json
import math
from pathlib import Path
import pysam

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location('phasing', HERE/'02.2_phasing_rules.py')
phasing = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(phasing)
CALLERS = ('Clairs', 'DeepSomatic', 'longcallD')
REFERENCES = ('DSA', 'CHM13', 'GRCh38')
MISSING = (None, '', '.', 'NA')
FILTER_POLICY = 'site_depth_mean_plusminus_3SD_all_regions_v3'

# ---- 1. Native alleles: pure-indel normalization is unchanged from GTOP ----
def is_simple_indel(ref, alt):
    """Exclude delins; shared VCF padding may surround a pure insertion/deletion."""
    ref, alt = ref.upper(), alt.upper()
    if not ref or not alt or len(ref) == len(alt) or set(ref + alt) - set('ACGT'):
        return False
    while ref and alt and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    return bool(ref) != bool(alt)

def normalize(fasta, chrom, pos, ref, alt):
    ref, alt = ref.upper(), alt.upper()
    if not ref or not alt or set(ref + alt) - set('ACGT') or ref == alt:
        return None
    if fasta.fetch(chrom, pos - 1, pos - 1 + len(ref)).upper() != ref:
        raise ValueError(f'REF/FASTA mismatch: {chrom}:{pos}:{ref}:{alt}')
    while ref[-1] == alt[-1]:
        if min(len(ref), len(alt)) == 1:
            if pos == 1:
                break
            previous = fasta.fetch(chrom, pos - 2, pos - 1).upper()
            if previous not in 'ACGT':
                break
            ref, alt, pos = previous + ref, previous + alt, pos - 1
        ref, alt = ref[:-1], alt[:-1]
    while min(len(ref), len(alt)) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return chrom, pos, ref, alt

def identity(chrom, pos, ref, alt):
    return '{}:{}:{}:{}'.format(chrom, pos, ref, alt)

def ref_name(name, sizes):
    if name in sizes:
        return name
    candidates = [n for n in sizes if (n[3:] if n.startswith('chr') else n) == (name[3:] if name.startswith('chr') else name)]
    if len(candidates) == 1:
        return candidates[0]
    raise ValueError('Missing/ambiguous reference contig: ' + name)

# ---- 2. Distinct events and native/selected-homolog clustering ----
def key(row):
    return row['chrom'], int(row['pos']), row['ref'], row['alt']

def members(row):
    value = row.get('gnomad_query_member_ids')
    if value in MISSING:
        value = row.get('member_ids')
        flipped = str(row.get('flipped_alleles', '')).lower() == 'true'
    else:
        flipped = False
    result = {key(row)}
    if value not in MISSING:
        for item in value.split(';'):
            chrom, pos, ref, alt = item.rsplit(':', 3)
            if int(pos) < 1 or not ref or not alt:
                raise ValueError('Invalid collapsed member: ' + item)
            result.add((chrom, int(pos), alt if flipped else ref, ref if flipped else alt))
    return result

def dsa_events(rows):
    # Shared verified member alleles denote one event, even across input rows.
    parent = {row['id']: row['id'] for row in rows}

    def find(identity):
        while parent[identity] != identity:
            parent[identity] = parent[parent[identity]]
            identity = parent[identity]
        return identity

    owners = {}
    for row in rows:
        for allele in members(row):
            if allele in owners:
                a, b = find(row['id']), find(owners[allele])
                parent[max(a, b)] = min(a, b)
            else:
                owners[allele] = row['id']
    return {row['id']: find(row['id']) for row in rows}

def anchors(row, homolog_aware):
    locations = {(row['chrom'], int(row['pos'])): 'native'}
    if not homolog_aware:
        return locations
    for chrom, pos, _, _ in members(row):
        locations.setdefault((chrom, pos), 'collapsed_member')
    chrom, pos = row.get('homolog_chrom'), row.get('homolog_pos')
    if (chrom in MISSING) != (pos in MISSING):
        raise ValueError('Incomplete selected homolog coordinate: ' + row['id'])
    if chrom not in MISSING:
        if int(pos) < 1:
            raise ValueError('Invalid selected homolog position: ' + row['id'])
        # Only the selected, assessed HAL target is used, never all possible hits.
        locations.setdefault((chrom, int(pos)), 'selected_HAL_homolog')
    return locations

def clustered_events(groups, window, minimum):
    removed, windows, marked_anchors = set(), [], set()
    for chrom, observations in sorted(groups.items()):
        group = sorted(set(observations))
        counts, right = Counter(), 0
        differences = [0] * (len(group) + 1)
        for left, (pos, event) in enumerate(group):
            while right < len(group) and group[right][0] - pos <= window:
                counts[group[right][1]] += 1
                right += 1
            if len(counts) >= minimum:
                differences[left] += 1
                differences[right] -= 1
                windows.append(dict(chrom=chrom, start=pos, end=group[right-1][0],
                                    distinct_events=len(counts), observations=right-left))
            counts[event] -= 1
            if counts[event] == 0:
                del counts[event]
        active = 0
        for index, (pos, event) in enumerate(group):
            active += differences[index]
            if active:
                removed.add(event)
                marked_anchors.add((chrom, pos, event))
    return removed, windows, marked_anchors

# ---- 3. Sequence-context rules: retain homopolymer filtering, skip GA-rich gate ----
def check_homopolymer(sequence):
    candidate_homopolymers = []

    last_base = sequence[0]
    homopolymer_length = 1

    for base in sequence[1:]:
        if base == last_base:
            homopolymer_length += 1
        elif base != last_base:
            candidate_homopolymers.append((homopolymer_length, last_base))
            homopolymer_length = 1
        last_base = base

    candidate_homopolymers.append((homopolymer_length, last_base))

    homopolymers = [f'{x[0]}{x[1]}' for x in candidate_homopolymers if x[0] > 4]

    if homopolymers:    
        return (';'.join(homopolymers))
    else:
        return 'NA'

def rc(allele):
    if allele == 'A':
        return 'T'
    elif allele == 'C':
        return 'G'
    elif allele == 'G':
        return 'C'
    elif allele == 'T':
        return 'A'
    else:
        return None

def calculate_percent(base_counts, sequence_length, base_1, base_2):
    return (base_counts.get(base_1, 0) + base_counts.get(base_2, 0)) / sequence_length

def get_base_content(base_counts, sequence_length, base_1, base_2):
    forward_percent = calculate_percent(base_counts, sequence_length, base_1, base_2)
    reverse_percent = calculate_percent(base_counts, sequence_length, rc(base_1), rc(base_2))

    if forward_percent >= reverse_percent:
        return forward_percent, 'forward'
    else:
        return reverse_percent, 'reverse'

def check_sequence_context(chrom, pos, fasta):
    length = fasta.get_reference_length(chrom)
    if not 1 <= pos <= length:
        raise ValueError(f'Position outside reference: {chrom}:{pos}')
    local_sequence = ('N' * max(0, 6-pos) +
                      fasta.fetch(chrom, max(0, pos-6), min(length, pos+5)).upper() +
                      'N' * max(0, pos+5-length))
    sequence_length = len(local_sequence)
    base_counts = Counter(local_sequence)

    ga_content, ga_direction = get_base_content(base_counts, sequence_length, 'G', 'A')
    gc_content, gc_direction = get_base_content(base_counts, sequence_length, 'G', 'C')
    homopolymers = check_homopolymer(local_sequence)

    return ga_content, ga_direction, gc_content, homopolymers, local_sequence

def new_homopolymer_filter(homopolymers, ref, alt, local_sequence):
    if homopolymers == 'NA':
        return True

    if ref != local_sequence[5] and alt != local_sequence[5]:
        if rc(ref) != local_sequence[5] and rc(alt) != local_sequence[5]:
            raise ValueError('Your sequence may be incorrectly defined! Check indexing.')

    left_flank = local_sequence[0:5] 
    right_flank = local_sequence[6:11]

    homopolymers = homopolymers.split(';')
    for h in homopolymers:
        count = int(h[:-1]) 
        base = h[-1]
        homo_seq = base * count

        is_adjacent = (left_flank == homo_seq) or (right_flank == homo_seq)
        flank_len = min(count - 1, 5)

        left  = left_flank[-flank_len:]
        right = right_flank[:flank_len]
        target = base * (flank_len + 1)

        part_of_five_prime = (left + ref == target) or (left + alt == target)
        part_of_three_prime = (ref + right == target) or (alt + right == target)


        if is_adjacent and base in (ref, alt):
            return False
        if part_of_five_prime or part_of_three_prime:
            return False
        
    return True

# ---- 4. Public-reference DSA-encoded ALT and mapping/ploidy gates ----
def three_haplotype(row):
    if str(row.get('ploidy'))!='2':return False,'NA','not_diploid'
    if row.get('phasing_mode')!='nearest_germline' or str(row.get('marker_pos','NA')) in ('','NA','None'):
        return False,'NA','no_independent_germline_marker'
    try:both,germ,var,none=[int(row[k]) for k in ['case_both','case_germ_only','case_var_only','case_none']]
    except (KeyError,TypeError,ValueError):return False,'NA','missing_joint_counts'
    if min(both,germ,var,none)<0:raise ValueError('Negative joint molecule count')
    if both>=2 and germ>=2 and none>=2 and var<=1:
        return True,'ALT_linked_to_marker_ALT','NA'
    if var>=2 and germ>=2 and none>=2 and both<=1:
        return True,'ALT_linked_to_marker_REF','NA'
    return False,'NA','three_haplotype_pattern_absent'

def classify_mapping(paths):
    valid=[p for p in paths if p['status']=='mapped']
    encoded=sorted({int(p['hap']) for p in valid if p['dsa_reference_base'].upper()==p['alt'].upper()})
    if encoded:return True,encoded,'ALT_observed_in_forward_unique_DSA_mapping'
    if any(p['status'] in ('multiple_DSA_targets','multiple_DSA_context_targets','inconsistent_forward_flanks') for p in paths):
        return False,[],'unresolved_DSA_mapping'
    return False,[],'no_ALT_in_comparable_DSA_mapping' if valid else 'no_comparable_DSA_mapping'

def apply_gate(row,paths):
    encoded,haps,status=classify_mapping(paths)
    supported,pattern,reason=three_haplotype(row)
    hap_status={}
    for hap in (1,2):
        options=[p for p in paths if int(p['hap'])==hap]
        # The mapper resolves duplicate chain records of the same target before
        # this gate. Require exactly one compatible, unambiguous full-allele map.
        hap_status[hap]=options[0]['status'] if len(options)==1 else ('multiple_DSA_targets' if options else 'missing_mapping')
    both=all(hap_status[h]=='mapped' for h in (1,2))
    haploid = str(row.get('ploidy')) == '1'
    zero_copy = str(row.get('ploidy')) == '0'
    reliable = any(hap_status[h] == 'mapped' for h in (1, 2)) if haploid else both
    # Only confirmed single-copy regions relax the two-haplotype requirement.
    # Multiple/inconsistent targets on either route still make the mapping unsafe.
    if haploid and any(hap_status[h] in ('multiple_DSA_targets', 'multiple_DSA_context_targets',
                                        'inconsistent_forward_flanks') for h in (1, 2)):
        reliable = False
    reasons=[]
    if zero_copy:
        reasons.append('sample_ploidy_zero')
    elif not reliable:
        reasons.append('DSA_mapping_not_reliable_for_sample_ploidy' if haploid else
                       'DSA_mapping_not_reliable_on_both_haplotypes')
    if encoded:reasons.append('DSA_assembly_REF_equals_current_ALT')
    result=dict(row,DSA_ALT_encoded=str(encoded),DSA_ALT_encoded_haplotypes=';'.join(map(str,haps)) or 'NA',
                DSA_assembly_mapping_status=status,DSA_three_haplotype_supported=str(supported),
                DSA_three_haplotype_pattern=pattern,
                DSA_hap1_mapping_status=hap_status[1],DSA_hap2_mapping_status=hap_status[2],
                DSA_both_haplotypes_mapped=str(both),
                DSA_required_haplotype_mappings=0 if zero_copy else 1 if haploid else 2,
                DSA_mapping_ploidy=row.get('ploidy','unassessed'),
                DSA_assembly_gate_status=('REJECT_zero_copy' if zero_copy else
                                         'REJECT_unreliable_DSA_mapping' if not reliable else
                                          'REJECT_ALT_equals_DSA_REF' if encoded else 'PASS_not_encoded'))
    if reasons:
        previous=row.get('rejection_reason','NA')
        result['rejection_reason']=';'.join(([previous] if previous not in ('','NA') else [])+reasons)
    return result,not reasons

# ---- 5. Coverage and VAF gates; boundary equality passes ----
def apply_region_gate(row, moments):
    """Apply the same inclusive mean +/-3SD range to every region."""
    depth = Decimal(str(row['coverage_site_depth']))
    lower, upper = (Decimal(str(row[key])) for key in ('coverage_lower', 'coverage_upper'))
    if not all(value.is_finite() for value in (depth, lower, upper)) or depth < 0 or lower > upper:
        raise ValueError('Invalid coverage depth or bounds')
    rejected = depth < lower or depth > upper
    row.update(coverage_filter_policy=FILTER_POLICY, coverage_would_reject=str(rejected))
    for key in list(row):
        if key.startswith('coverage_SD_satellite_'):
            row.pop(key)
    if rejected:
        return 'coverage_site_low' if depth < lower else 'coverage_site_high'
    return None
def count(row, field):
    value = int(row[field])
    if value < 0:
        raise ValueError('Negative read count: ' + field)
    return value

def selected_counts(row, reference):
    if row.get('phasing_mode') == 'haploid_site':
        if str(row.get('ploidy')) != '1' or row['PB_PHASING'] != 'MOSAIC_PHASED':
            raise ValueError('Inconsistent post-filter haploid evidence')
        return 'phased', 'haploid_all_passing_HiFi', count(row, 'hifi_alt_reads'), count(row, 'hifi_passed_depth')
    if reference == 'DSA' and row.get('phasing_mode') == 'dsa_remap':
        label = row['PB_PHASING']
        if label == 'MOSAIC_PHASED':
            hap = row['phasing_mutant_haplotype']
            if hap not in ('h1', 'h2'):
                raise ValueError('Missing mutant haplotype from DSA phasing')
            return 'phased', hap, count(row, 'hifi_'+hap+'_alt'), count(row, 'hifi_'+hap+'_dp')
        if label != 'UNABLE_TO_PHASE':
            raise ValueError('Unexpected post-filter DSA phasing classification')
        return 'unphased', ('native_only_passing_HiFi_no_homolog' if row.get('force_unphased_no_homolog') == 'True' else 'all_passing_HiFi'), count(row, 'hifi_alt_reads'), count(row, 'hifi_passed_depth')
    if reference == 'DSA':
        model = row['hifi_binom_model']
        if model == 'phased_p0.9':
            if row['is_germline'] == 'True' or row['haplotype'] not in ('h1', 'h2'):
                raise ValueError('Inconsistent DSA phased model/haplotype')
            hap = row['haplotype']
            return 'phased', hap, count(row, 'hifi_'+hap+'_alt'), count(row, 'hifi_'+hap+'_dp')
        if model != 'pooled_p0.5':
            raise ValueError('Missing or unknown DSA phase model: ' + model)
    else:
        label = row['PB_PHASING']
        if label == 'MOSAIC_PHASED':
            both, germ, var, none = [count(row, name) for name in
                                    ('case_both', 'case_germ_only', 'case_var_only', 'case_none')]
            if both == var:
                raise ValueError('Phased variant has no unique mutant haplotype')
            alt, depth, basis = ((both, both+germ, 'marker_ALT') if both > var else
                                 (var, var+none, 'marker_REF'))
            if row.get('phasing_mode') == 'hp_ps':
                basis = 'HP2' if both > var else 'HP1'
            return 'phased', basis, alt, depth
        if label != 'UNABLE_TO_PHASE':
            raise ValueError('Unexpected post-filter phasing classification: ' + label)
    return 'unphased', ('native_only_passing_HiFi_no_homolog' if row.get('force_unphased_no_homolog') == 'True' else 'all_passing_HiFi'), count(row, 'hifi_alt_reads'), count(row, 'hifi_passed_depth')

def annotate_vaf(row, reference):
    group, basis, alt, depth = selected_counts(row, reference)
    if not 0 <= alt <= depth or depth == 0:
        raise ValueError('Require 0 <= selected ALT <= depth and depth > 0')
    # Integer comparisons preserve equality at 0.7 and 0.35 exactly.
    passed = 10*alt <= 7*depth if group == 'phased' else 20*alt <= 7*depth
    row.update(vaf_filter_group=group, vaf_filter_basis=basis,
               vaf_filter_alt=alt, vaf_filter_depth=depth, vaf_filter_fraction=alt/depth,
               vaf_filter_upper='0.7' if group == 'phased' else '0.35',
               vaf_filter_pass=str(passed))
    return passed

# ---- 6. Candidate tables and independent >=2/3 caller consensus ----
def read_table(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write_table(path, rows, fields=()):
    path = Path(path)
    names = list(dict.fromkeys(list(fields) + [name for row in rows for name in row]))
    with path.open('w') as handle:
        writer = csv.DictWriter(handle, fieldnames=names, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    path.chmod(0o755)


def flag(value):
    if str(value).lower() not in ('true', 'false'):
        raise ValueError('Expected explicit True/False evidence, received ' + str(value))
    return str(value).lower() == 'true'


def consensus(args):
    observed = defaultdict(set)
    with pysam.FastaFile(args.fasta) as fasta:
        sizes = dict(zip(fasta.references, fasta.lengths))
        for caller, path, sample in zip(CALLERS, args.vcfs, args.samples):
            with pysam.VariantFile(path) as vcf:
                if caller == 'longcallD' and ('SOMATIC' not in vcf.header.info or
                        vcf.header.info['SOMATIC'].type != 'Flag'):
                    raise ValueError('longcallD requires INFO/SOMATIC Flag')
                if sample not in vcf.header.samples:
                    raise ValueError('Caller VCF sample missing: ' + sample)
                for record in vcf:
                    if set(record.filter) != {'PASS'}:
                        continue
                    if caller == 'longcallD' and not record.info.get('SOMATIC', False):
                        continue
                    if 'GT' in record.format:
                        gt = record.samples[sample].get('GT')
                        if gt is None or all(allele is None for allele in gt):
                            continue
                    chrom = ref_name(record.chrom, sizes)
                    length = vcf.header.contigs[record.chrom].length
                    if length and length != sizes[chrom]:
                        raise ValueError('Caller/FASTA contig length mismatch')
                    ref = record.ref.upper()
                    for alt in record.alts or ():
                        alt = alt.upper()
                        if not ref or not alt or set(ref + alt) - set('ACGT') or ref == alt:
                            continue
                        snv = len(ref) == len(alt) == 1
                        if (args.kind == 'SNV') != snv:
                            continue
                        if not snv and not is_simple_indel(ref, alt):
                            continue
                        allele = (chrom, record.pos, ref, alt) if snv else normalize(
                            fasta, chrom, record.pos, ref, alt)
                        if allele is None:
                            continue
                        c, pos, r, a = allele
                        if fasta.fetch(c, pos-1, pos-1+len(r)).upper() != r:
                            raise ValueError('Candidate REF/FASTA mismatch')
                        observed[allele].add(caller)
    rows = []
    for allele, callers in sorted(observed.items()):
        if len(callers) < 2:
            continue
        chrom, pos, ref, alt = allele
        rows.append(dict(reference=args.reference, chrom=chrom, pos=pos, ref=ref, alt=alt,
                         id=identity(*allele), callers=','.join(c for c in CALLERS if c in callers),
                         n_callers=len(callers)))
    write_table(args.output, rows, ['reference', 'chrom', 'pos', 'ref', 'alt', 'id', 'callers', 'n_callers'])


# ---- 7. Native-reference candidates, DSA mask/HAL groups and population AF ----
def stage1(args):
    candidates = read_table(args.consensus)
    if any(row['reference'] != args.reference for row in candidates):
        raise ValueError('Consensus table must contain only the requested reference')
    native = {}
    with pysam.FastaFile(args.fasta) as fasta:
        for row in candidates:
            callers = set(row['callers'].split(',')) & set(CALLERS)
            if int(row['n_callers']) < 2 or len(callers) < 2:
                raise ValueError('Each native allele must independently pass caller consensus')
            allele = normalize(fasta, *key(row))
            if allele is None:
                raise ValueError('Native allele is invalid')
            item = native.setdefault(allele, dict(
                chrom=allele[0], pos=allele[1], ref=allele[2], alt=allele[3],
                id=identity(*allele), _callers=set()))
            item['_callers'].update(callers)
    evidence = {}
    for row in read_table(args.annotations):
        allele = key(row)
        if allele in evidence:
            raise ValueError('Duplicate target-native annotation allele')
        evidence[allele] = row
    groups = defaultdict(list)
    rejected = []
    for allele, row in native.items():
        annotation = evidence[allele]  # Missing evidence must not imply PASS.
        row['_evidence'] = annotation
        if args.reference == 'DSA' and flag(annotation['assembly_masked']):
            row['rejection_reason'] = 'assembly_mask'
            rejected.append(row)
            continue
        # HAL supplies coordinate groups for SNVs and allele-aware groups for indels.
        group = annotation['homolog_group'] if args.reference == 'DSA' else row['id']
        if group in MISSING:
            raise ValueError('DSA requires an explicit homolog group, including singleton groups')
        groups[group].append(row)
    kept = []
    for members in groups.values():
        members.sort(key=lambda row: (0 if row['chrom'].startswith('haplotype1') else 1, row['id']))
        row = dict(members[0])
        callers = set().union(*(member['_callers'] for member in members))
        row.update(callers=','.join(c for c in CALLERS if c in callers), n_callers=len(callers),
                   member_ids=';'.join(sorted(member['id'] for member in members)))
        frequencies = []
        for member in members:
            # Native-resource matching (including REF/ALT swaps) is prepared evidence.
            for value in member['_evidence']['gnomad_AF'].split(';'):
                if value not in MISSING:
                    af = float(value)
                    if not math.isfinite(af) or not 0 <= af <= 1:
                        raise ValueError('Invalid candidate-ALT gnomAD AF')
                    frequencies.append(af)
        excluded = any(value >= args.gnomad_af for value in frequencies)
        row.update(gnomad_AF=';'.join(map(str, frequencies)) or 'NA',
                   gnomad_excluded=str(excluded).lower())
        if excluded:
            row['rejection_reason'] = 'gnomad_AF'
        (rejected if excluded else kept).append(row)
    for row in kept + rejected:
        for field in ('_callers', '_evidence'):
            row.pop(field, None)
    fields = ['chrom', 'pos', 'ref', 'alt', 'id', 'callers', 'n_callers', 'member_ids',
              'gnomad_AF', 'gnomad_excluded']
    write_table(args.output, kept, fields)
    write_table(str(args.output) + '.rejected.tsv', rejected, fields + ['rejection_reason'])


# ---- 8. Evidence filters in the current GTOP scientific order ----
def prepare_read_counts(row, reference):
    if reference == 'DSA':
        alt, depth = [0 if row[name] == 'NA' else int(row[name]) for name in
                      ('hifi_passed_alt', 'hifi_passed_dp')]
        forward, reverse = (0, 0) if row['hifi_passed_alt_strands'] == 'NA' else map(
            int, row['hifi_passed_alt_strands'].split(';'))
        row.update(hifi_alt_reads=alt, hifi_passed_depth=depth,
                   hifi_alt_forward=forward, hifi_alt_reverse=reverse)
    alt, depth, forward, reverse = [int(row[name]) for name in
        ('hifi_alt_reads', 'hifi_passed_depth', 'hifi_alt_forward', 'hifi_alt_reverse')]
    if not 0 <= alt <= depth or min(forward, reverse) < 0 or forward + reverse != alt:
        raise ValueError('Inconsistent passing ALT/depth/strand evidence')
    return alt >= 2


def homopolymer_passes(row, fasta):
    ga, direction, gc, homopolymers, sequence = check_sequence_context(
        row['chrom'], int(row['pos']), fasta)
    row.update(ga_content_10bp=ga, gc_content_10bp=gc, homopolymers_10bp=homopolymers)
    return new_homopolymer_filter(homopolymers, row['ref'], row['alt'], sequence)


def remove_clusters(rows, reference):
    events = dsa_events(rows) if reference == 'DSA' else {row['id']: row['id'] for row in rows}
    groups = defaultdict(list)
    for row in rows:
        for chrom, pos in anchors(row, reference == 'DSA'):
            groups[chrom].append((pos, events[row['id']]))
    removed, _, _ = clustered_events(groups, window=1000, minimum=2)
    return [row for row in rows if events[row['id']] not in removed], [
        row for row in rows if events[row['id']] in removed]


def nearby_passes(row):
    events = json.loads(row['nearby_mutations'])
    return not any(1 <= abs(int(event['distance_bp'])) <= 10 and
                   int(event['high_quality_ALT_reads']) >= 2 for event in events)


def boundary_passes(row):
    if (row['hifi_alt_alignment_boundary_evidence_policy'] !=
            'passing_ALT_native_projection_aligned_query_span_100bp_v1' or
            row['hifi_alt_no_nearby_indel_evidence_policy'] !=
            'passing_ALT_native_projection_reference_20bp_exclude_candidate_indel_v1'):
        raise ValueError('Use current GTOP boundary/local-indel evidence')
    alt, interior, clean = [int(row[key]) for key in
        ('hifi_alt_reads', 'hifi_alt_alignment_interior_reads', 'hifi_alt_no_nearby_indel_reads')]
    if not 0 <= interior <= alt or not 0 <= clean <= alt:
        raise ValueError('ALT boundary/nearby-indel counts exceed passing ALT')
    # Evidence definitions: >=100 aligned query bp from both ends;
    # no other indel within inclusive +/-20 reference bp, excluding equivalent candidate indels.
    row.update(hifi_alt_alignment_interior_fraction=interior / alt,
               hifi_alt_no_nearby_indel_fraction=clean / alt)
    return 2 * interior >= alt and 2 * clean >= alt


def coverage_passes(row, moments, reference):
    expected = 'primary_alignment_site_depth_MAPQ0_BQ0_dedup_names_homolog_union_v3'
    if row['coverage_site_policy'] != expected:
        raise ValueError('Require original-BAM site coverage, not passing-read ALT depth')
    factor = (0.5 if str(row['ploidy']) == '1' and
              (reference != 'DSA' or row.get('ploidy_basis') == 'male_nonPAR') else 1.0)
    mean, sd = moments['mean'] * factor, moments['sd'] * factor
    row.update(coverage_lower=mean - 3 * sd, coverage_upper=mean + 3 * sd,
               coverage_ploidy_factor=factor, coverage_threshold_reference='GRCh38' if reference == 'DSA' else reference)
    return apply_region_gate(row, moments) is None


def hprc_read_evidence(args):
    original = {row['id']: row for path in args.stage1 for row in read_table(path)}
    passing = {}
    for row in read_table(args.hprc):
        variant_id = row['variant_id']
        old = original.get(variant_id)
        if (old is None or (row['chrom'], str(row['pos'])) != (old['chrom'], str(old['pos'])) or
                {row['ref'], row['alt']} != {old['ref'], old['alt']}):
            raise ValueError('HPRC output does not descend from these stage-1 alleles')
        if variant_id in passing or not row['hprc_status'].startswith('PASS'):
            raise ValueError('Use unique passing HPRC output from the current candidates')
        flipped = (row['ref'], row['alt']) != (old['ref'], old['alt'])
        if flipped != flag(row['flipped_alleles']):
            raise ValueError('Inconsistent HPRC allele-flip annotation')
        if flipped and (args.reference != 'DSA' or len(row['ref']) != 1 or len(row['alt']) != 1):
            raise ValueError('Only DSA SNVs may flip REF/ALT during HPRC filtering')
        passing[variant_id] = row
    evidence = read_table(args.input)
    fields = list(evidence[0]) if evidence else ['chrom', 'pos', 'ref', 'alt', 'id']
    if len({key(row) for row in evidence}) != len(evidence):
        raise ValueError('Duplicate native candidate read evidence')
    rows, observed = [], set()
    for row in evidence:
        row['id'] = row.get('id') or row['variant_id']
        variant_id = row.get('variant_id') or row['id']
        old = original.get(variant_id)
        if (old is None or (row['chrom'], str(row['pos'])) != (old['chrom'], str(old['pos'])) or
                {row['ref'], row['alt']} != {old['ref'], old['alt']}):
            raise ValueError('Read evidence does not descend from these stage-1 alleles')
        if variant_id not in passing:
            continue
        hprc = passing[variant_id]
        if key(row) != key(hprc):
            raise ValueError('Regenerate read evidence in the HPRC output allele direction')
        if variant_id in observed:
            raise ValueError('Duplicate read evidence for a passing HPRC candidate')
        if flag(hprc['flipped_alleles']) and not flag(row.get('post_hprc_gnomad_rechecked', 'False')):
            raise ValueError('HPRC-flipped ALT requires matching post-flip gnomAD evidence')
        for name, value in hprc.items():
            if name.startswith('hprc_') or name in (
                    'variant_id', 'variant_class', 'flipped_alleles', 'original_ref',
                    'original_alt', 'member_ids'):
                row[name] = value
        if flag(hprc['flipped_alleles']):
            row['hprc_requires_postflip_gnomad'] = 'False'
        rows.append(row)
        observed.add(variant_id)
    if observed != set(passing):
        raise ValueError('Missing read evidence for passing HPRC candidates')
    return rows, fields


def stage2(args):
    rows, fields = hprc_read_evidence(args)
    baseline = json.loads(Path(args.baseline).read_text())
    moments = baseline.get('moments', baseline)
    if (moments['policy'] != 'nonSD_nonSatellite_primary_ACGT_positive_1kb_trim2pct_v3' or
            moments['exclude_flags'] != 3844 or moments['mapq'] != 0):
        raise ValueError('Use the retained GTOP coverage baseline')
    rejected, counts = [], []

    def gate(name, predicate):
        nonlocal rows
        kept, before = [], len(rows)
        for row in rows:
            if predicate(row):
                kept.append(row)
            else:
                row['rejection_reason'] = name
                rejected.append(row)
        rows = kept
        counts.append(dict(stage=name, input=before, retained=len(rows), removed=before-len(rows)))

    gate('gnomad', lambda row: not flag(row['gnomad_excluded']))
    gate('ALT_support', lambda row: prepare_read_counts(row, args.reference))
    for row in rows:
        if args.reference == 'DSA':
            phasing.classify_dsa(row)
        else:
            phasing.classify_linear(row)
    gate('GERMLINE', lambda row: row['PB_PHASING'] != 'GERMLINE')
    gate('ARTIFACT', lambda row: row['PB_PHASING'] != 'ARTIFACT')
    if args.reference == 'DSA':
        gate('homolog_ALT', lambda row: row['alt'] != row['homolog_ref_allele'])
    else:
        gate('sample_ploidy_zero', lambda row: str(row['ploidy']) != '0')
    # UNABLE_TO_PHASE survives. Binomial/BH columns remain annotations; no P/q gate.
    with pysam.FastaFile(args.fasta) as fasta:
        gate('homopolymer', lambda row: homopolymer_passes(row, fasta))
    gate('ALT_both_strands', lambda row: int(row['hifi_alt_forward']) >= 1 and int(row['hifi_alt_reverse']) >= 1)
    before = len(rows)
    rows, clustered = remove_clusters(rows, args.reference)
    for row in clustered:
        row['rejection_reason'] = 'cluster_1000bp_ge2'
    rejected.extend(clustered)
    counts.append(dict(stage='clusters', input=before, retained=len(rows), removed=len(clustered)))
    gate('nearby_mutation_10bp_ALTge2', nearby_passes)
    if args.reference != 'DSA':
        def assembly_passes(row):
            result, passed = apply_gate(row, json.loads(row['DSA_assembly_mappings']))
            row.update(result)
            return passed
        gate('DSA_encoded_ALT_or_mapping', assembly_passes)
    gate('ALT_alignment_boundary_and_nearby_indel', boundary_passes)
    gate('coverage', lambda row: coverage_passes(row, moments, args.reference))
    gate('VAF', lambda row: annotate_vaf(row, args.reference))
    for row in rows:
        row['hifi_vaf'] = int(row['hifi_alt_reads']) / int(row['hifi_passed_depth'])
    write_table(args.output, rows, fields + ['hifi_vaf'])
    write_table(str(args.output) + '.rejected.tsv', rejected, fields + ['rejection_reason'])
    write_table(str(args.output) + '.stages.tsv', counts, ['stage', 'input', 'retained', 'removed'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='action', required=True)
    p = sub.add_parser('consensus')
    p.add_argument('--kind', choices=['SNV', 'INDEL'], required=True)
    p.add_argument('--vcfs', nargs=3, required=True)
    p.add_argument('--samples', nargs=3, required=True)
    p = sub.add_parser('stage1')
    p.add_argument('--consensus', required=True)
    p.add_argument('--annotations', required=True)
    p.add_argument('--gnomad-af', type=float, default=0.0001)
    p = sub.add_parser('stage2')
    p.add_argument('--stage1', nargs=2, required=True)
    p.add_argument('--hprc', required=True)
    p.add_argument('--input', required=True)
    p.add_argument('--baseline', required=True)
    for command in sub.choices.values():
        command.add_argument('--reference', choices=REFERENCES, required=True)
        command.add_argument('--fasta', required=True)
        command.add_argument('--output', required=True)
    args = parser.parse_args()
    globals()[args.action](args)


if __name__ == '__main__':
    main()
