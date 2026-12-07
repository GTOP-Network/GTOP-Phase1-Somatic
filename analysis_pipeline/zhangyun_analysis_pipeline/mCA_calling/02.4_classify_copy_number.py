#!/usr/bin/env python3
"""Attach PC-adjusted depth, filter autosomal events and apply UKB classification."""
import argparse
import csv
import math
from pathlib import Path


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan


def classify_ukb(row):
    """Upstream assign_event_type and CF rules; no UKB-specific cohort filters."""
    b, d = number(row['bdev']), number(row['depth'])
    missing = ('UNCLASSIFIED', 'invalid_or_missing_BAF_or_depth', math.nan)
    if not all(map(math.isfinite, (b, d))) or not 0 <= b <= 0.5:
        return missing
    vdj_regions = {'chr2': [(85000000,92000000)],
                   'chr7': [(35000000,40000000),(140000000,145000000)],
                   'chr14': [(20000000,25000000),(102000000,108000000)],
                   'chr22': [(20000000,25000000)]}
    start, end = int(row['bpStart']), int(row['bpEnd'])
    vdj = any(start>lo and end<hi for lo,hi in vdj_regions.get(row['chr'], []))
    state, status = ('LOSS', 'ukb_VDJ_loss') if vdj else ('CN-LOH', 'ukb_depth_BAF_threshold')
    # Upstream applies these strict thresholds AFTER the V(D)J assignment.
    if d > 0.8*b:
        state, status = 'GAIN', 'ukb_depth_BAF_threshold'
    if d < -0.6*b:
        state, status = 'LOSS', 'ukb_depth_BAF_threshold'
    fraction = 2*b if state=='CN-LOH' else 2*abs(d)
    return state, status, fraction

# ---- 1. Native measurements, length/artifact filters and UKB cell fractions ----
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('artifact_bed', type=Path)
    parser.add_argument('tissue')
    parser.add_argument('sex_file', type=Path)
    args = parser.parse_args()
    with (args.root / 'raw_hmm.calls.tsv').open() as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields, rows = reader.fieldnames, list(reader)
    sex = dict(line.split()[:2] for line in args.sex_file.read_text().splitlines() if line.strip())
    depth = {}
    if rows:
        with (args.root / 'depth.tsv').open() as handle:
            for row in csv.DictReader(handle, delimiter='\t'):
                key = tuple(row[name] for name in ('ID', 'chr', 'bpStart', 'bpEnd'))
                depth[key] = list(row.values())[4:6]
    for row in rows:
        key = tuple(row[name] for name in ('ID', 'chr', 'bpStart', 'bpEnd'))
        row['depth'], row['depthSE'] = depth.get(key, ('nan', 'nan'))
        row['sex'] = sex.get(row['ID'], 'U')
    artifacts = []
    for line in args.artifact_bed.read_text().splitlines():
        if line.strip() and not line.startswith('#'):
            chrom, start, end = line.split()[:3]
            artifacts.append((chrom, int(start), int(end)))
    output_fields = list(fields) + [name for name in (
        'filter', 'copy_number_state', 'classification_status', 'prior_source',
        'cell_fraction', 'cell_fraction_outside_0_1', 'tissue', 'cohort_calibration',
        'classification_method') if name not in fields]
    audit, retained = [], []
    for row in rows:
        if row['chr'] not in {f'chr{i}' for i in range(1, 23)}:
            raise ValueError('Autosomal classifier received a sex-chromosome event')
        start, end = int(row['bpStart']), int(row['bpEnd'])
        if start < 1 or end < start or int(row['length']) != end - start + 1:
            raise ValueError('Expected one-based inclusive native event intervals')
        filters = []
        if end - start + 1 < 1_000_000:
            filters.append('length_lt_1Mb')
        # The actual run used containment, with BED zero-based half-open coordinates.
        if any(chrom == row['chr'] and lo <= start - 1 and end <= hi
               for chrom, lo, hi in artifacts):
            filters.append('supplied_artifact_region')
        state, status, fraction = classify_ukb(row)
        if filters:
            state, status, fraction = 'UNCLASSIFIED', 'filtered', math.nan
        row.update(filter=';'.join(filters) or 'PASS', copy_number_state=state,
                   classification_status=status, prior_source='not_used',
                   cell_fraction=fraction,
                   cell_fraction_outside_0_1=bool(math.isfinite(fraction) and not 0 <= fraction <= 1),
                   tissue=args.tissue, cohort_calibration='REF_bias_trained_existing_depth_PCs',
                   classification_method='ukb')
        audit.append(row)
        if not filters:
            retained.append(row)
    for name, table in [('autosomal.calls.tsv', retained), ('autosomal.audit.tsv', audit)]:
        with (args.root / name).open('w') as handle:
            writer = csv.DictWriter(handle, output_fields, delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(table)


if __name__ == '__main__':
    main()
