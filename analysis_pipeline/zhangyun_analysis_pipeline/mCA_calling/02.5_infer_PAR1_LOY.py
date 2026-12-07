#!/usr/bin/env python3
"""Read-backed PAR1 allele depths -> donor-pooled orientation -> LOY = 1 - Y/X."""
import argparse
import collections
import csv
import gzip
import json
import math
from pathlib import Path
import subprocess

FIELDS = ['sample', 'donor', 'metadata_sex', 'phenotype', 'cell_fraction', 'status',
          'PAR1_X_fragments', 'PAR1_Y_fragments', 'phase_sets_used', 'flags', 'PAR1_phase_source']

def read_rows(path):
    with open(path) as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        return reader.fieldnames, list(reader)

def text_input(path):
    return gzip.open(path, 'rt') if str(path).endswith(('.gz', '.bgz')) else open(path)

def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan

def phase_map(path, donor):
    fields, rows = read_rows(path)
    if set(fields) != {'donor', 'pos', 'ref', 'alt', 'phase_set', 'hap1_allele'}:
        raise ValueError('PAR1 map requires donor,pos,ref,alt,phase_set,hap1_allele columns')
    result = {}
    for row in rows:
        if row['donor'] != donor:
            continue
        if (not 10001 <= int(row['pos']) <= 2781479 or row['hap1_allele'] not in ('0', '1')
                or row['phase_set'] in ('', '.', 'NA', 'nan')):
            raise ValueError('Invalid PAR1 phase-map row')
        key = (int(row['pos']), row['ref'], row['alt'])
        if key in result:
            raise ValueError('Duplicate donor/PAR1 variant in phase map')
        result[key] = (row['phase_set'], int(row['hap1_allele']))
    return result

# ---- 1. Correct PAR1 allele depths and sum within long-read phase sets ----
def male_par_counts(args):
    mapping = phase_map(args.par1_phase_map, args.donor)
    if not mapping:
        return dict(status='UNASSESSABLE_DONOR_ABSENT_FROM_PHASE_MAP',
                    phase_sets={}, phase_source='long_read_map')
    biases = {}
    with text_input(args.ref_bias_file) as handle:
        for line in handle:
            cells = line.split()
            if len(cells) < 6 or cells[0] not in ('chrX', 'chr23'):
                continue
            key = (int(cells[1]), cells[2], cells[3])
            if key not in mapping:
                continue
            ref, alt = float(cells[4]), float(cells[5])
            if ref < 0 or alt < 0 or not math.isfinite(ref + alt):
                raise ValueError('Invalid REF-bias counts')
            if ref + alt > 0 and 0.45 <= ref / (ref + alt) <= 0.55:
                biases[key] = alt / ref
    query = subprocess.run(['bcftools', 'query', '-s', args.sample, '-r', 'chrX:10001-2781479',
                              '-f', '%POS\t%REF\t%ALT[\t%GT\t%AD]\n', args.ad_bcf], stdout=subprocess.PIPE, text=True, check=True)
    counts = collections.defaultdict(lambda: dict(hap1=0.0, hap2=0.0, sites=0))
    seen = set()
    for line in query.stdout.splitlines():
        pos, ref, alt, gt, ad = line.rstrip().split('\t')
        key = (int(pos), ref, alt)
        if key not in mapping or key not in biases or gt not in ('0|1', '1|0', '0/1', '1/0'):
            continue
        if key in seen:
            raise ValueError('Duplicate variant in PAR1 AD input')
        seen.add(key)
        values = [number(value) for value in ad.split(',')]
        if len(values) != 2 or not all(math.isfinite(value) and value >= 0 for value in values):
            continue
        values[0] *= biases[key]
        ps, hap1 = mapping[key]
        counts[ps]['hap1'] += values[hap1]
        counts[ps]['hap2'] += values[1 - hap1]
        counts[ps]['sites'] += 1
    usable = {ps: value for ps, value in counts.items() if value['hap1'] + value['hap2'] > 0}
    return dict(status='PAR1_COUNTS_READY' if usable else 'UNASSESSABLE_NO_PHASED_PAR1_AD',
                phase_sets=usable, phase_sets_expected=sorted({value[0] for value in mapping.values()}),
                phase_source='long_read_map',
                method='deduplicated short-read AD, REF-bias corrected, long_read_map within PAR1 only')

# ---- 2. Pool male tissues to orient Y; preserve missing and discordant results ----

def cohort_loss(metrics):
    totals = collections.defaultdict(lambda: [0.0, 0.0])
    donor_samples = collections.Counter(result['donor'] for result in metrics)
    for result in metrics:
        for ps, value in result.get('phase_sets', {}).items():
            key = (result['donor'], ps)
            totals[key][0] += value['hap1']
            totals[key][1] += value['hap2']
    orientations = {key: (None if h1 == h2 else int(h2 < h1)) for key, (h1, h2) in totals.items()}
    rows = []
    for result in metrics:
        row = dict.fromkeys(FIELDS, 'nan')
        row['PAR1_phase_source'] = 'long_read_map'
        row.update(sample=result['sample'], donor=result['donor'], metadata_sex=result['sex'],
                   phenotype=result['phenotype'], status=result['status'], flags='')
        if result['status'] == 'PAR1_COUNTS_READY':
            x, y, used, flags, fractions = 0.0, 0.0, 0, [], []
            if donor_samples[result['donor']] < 2:
                flags.append('orientation_from_single_tissue_sample')
            for ps, value in result['phase_sets'].items():
                y_index = orientations.get((result['donor'], ps))
                if y_index is None:
                    flags.append('ambiguous_orientation:' + ps)
                    continue
                haps = [value['hap1'], value['hap2']]
                x += haps[1 - y_index]
                y += haps[y_index]
                used += 1
                if haps[1 - y_index] > 0:
                    fractions.append(1 - haps[y_index] / haps[1 - y_index])
            missing = set(result.get('phase_sets_expected', [])) - set(result['phase_sets'])
            if missing:
                flags.append('missing_phase_sets:' + ','.join(sorted(missing)))
            if fractions and min(fractions) < 0 < max(fractions):
                flags.append('phase_set_loss_direction_discordant')
            if used and x > 0 and not any(flag.startswith('ambiguous_orientation') for flag in flags):
                fraction = 1 - y / x
                row.update(cell_fraction=fraction, PAR1_X_fragments=x, PAR1_Y_fragments=y,
                           phase_sets_used=used, status='ESTIMATED_WITH_QC_FLAGS' if flags else 'ESTIMATED')
                if not 0 <= fraction <= 1:
                    flags.append('cell_fraction_outside_0_1')
            else:
                row['status'] = 'UNASSESSABLE_PAR1_ORIENTATION'
            row['flags'] = ';'.join(flags)
        rows.append(row)
    orientation_rows = [dict(donor=donor, phase_set=ps, Y_haplotype=None if orientation is None else orientation + 1,
                             pooled_hap1=totals[(donor, ps)][0], pooled_hap2=totals[(donor, ps)][1])
                        for (donor, ps), orientation in sorted(orientations.items())]
    return rows, orientation_rows

# ---- 3. Export per-sample counts; orient only after all male tissue samples finish ----
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='mode', required=True)
    sample = commands.add_parser('sample')
    for name in ['sample', 'donor', 'ad-bcf', 'ref-bias-file', 'par1-phase-map', 'output']:
        sample.add_argument('--' + name, required=True)
    cohort = commands.add_parser('cohort')
    cohort.add_argument('sample_results', type=Path)
    cohort.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.mode == 'sample':
        result = dict(sample=args.sample, donor=args.donor, sex='M', phenotype='LOY')
        result.update(male_par_counts(args))
        path = Path(args.output)
        path.write_text(json.dumps(result, indent=2) + '\n')
    else:
        _, samples = read_rows(args.sample_results)
        metrics = []
        for row in samples:
            if row['sex'] != 'M':
                continue
            result = json.loads((Path(row['result_dir']) / 'PAR1.counts.json').read_text())
            if result['sample'] != row['sample'] or result['donor'] != row['donor']:
                raise ValueError('Sample/donor mismatch in PAR1 counts')
            metrics.append(result)
        # Include every assayed male tissue in donor orientation, as in the actual run.
        # Plot-specific exclusions are applied after orientation, not to these sums.
        rows, orientation = cohort_loss(metrics)
        args.output.mkdir(parents=True, exist_ok=True)
        path = args.output / 'without_imputation.LOY.tsv'
        with path.open('w') as handle:
            writer = csv.DictWriter(handle, FIELDS, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
        direction = args.output / 'without_imputation.PAR1_orientation.json'
        direction.write_text(json.dumps(orientation, indent=2) + '\n')

if __name__ == '__main__':
    main()
