#!/usr/bin/env python3
import collections, csv, json, math, re, statistics, sys
from pathlib import Path
from types import SimpleNamespace


def write_rows(path, fields, rows):
    with open(path, "w") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


PAPER = 'https://www.biorxiv.org/content/10.64898/2026.10.27.760146v1.full#sec-13'

UKB_CLASSIFIER = 'https://github.com/tangdavid/mCAs_WGS/blob/main/UKB/make_calls/filter_mCA_calls.py'

CLASSES = ('GAIN', 'LOSS', 'CN-LOH')

CALL_FIELDS = 'ID sex chr bpStart bpEnd length p q nHets avgHetDist bdev bdevSE depth depthSE LOD nFlips'.split()

ANNOTATED_CALL_FIELDS = CALL_FIELDS + ['depthSE_MAD']

EXTRA_FIELDS = ['filter', 'copy_number_state', 'classification_status', 'prior_source',
                'posterior_GAIN', 'posterior_LOSS', 'posterior_CN_LOH',
                'cell_fraction', 'cell_fraction_outside_0_1', 'tissue', 'cohort_calibration',
                'classification_method']

def read_rows(path):
    with open(path) as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError('Missing/duplicate TSV columns: ' + str(path))
        rows = list(reader)
        if any(None in row or None in row.values() for row in rows):
            raise ValueError('Malformed TSV row: ' + str(path))
        return reader.fieldnames, rows

def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return math.nan

def robust_depth(calls_file, bins_file, output):
    """Append depthSE_MAD=1.4826*MAD/sqrt(n); preserve all native fields.

    Native bins use zero-based half-open coordinates. Exclude CNV-masked bins,
    zero/invalid expected counts, and require at least two usable 1-kb bins.
    Native depth and its Poisson depthSE are kept exactly as supplied.
    """
    fields, rows = read_rows(calls_file)
    if fields not in (CALL_FIELDS, ANNOTATED_CALL_FIELDS):
        raise ValueError('Unexpected native call-table schema')
    lookup = {}
    for row in rows:
        key = (row['ID'], f'{row["chr"]}:{row["bpStart"]}-{row["bpEnd"]}')
        if key in lookup:
            raise ValueError('Duplicate event interval')
        lookup[key] = row
    values = collections.defaultdict(list)
    if rows:
        fields_bin, bins = read_rows(bins_file)
        required = {'ID', 'region', 'bpStart', 'bpEnd', 'OBSreads', 'EXPreads', 'inCNV'}
        if not required <= set(fields_bin):
            raise ValueError('Unrecognized native bin-level depth output')
        seen = set()
        for row in bins:
            key = (row['ID'], row['region'])
            if key not in lookup:
                raise ValueError('Bin output has an unexpected event')
            coordinate = (*key, row['bpStart'], row['bpEnd'])
            if coordinate in seen:
                raise ValueError('Duplicate depth bin')
            seen.add(coordinate)
            if int(row['bpEnd']) - int(row['bpStart']) != 1000:
                raise ValueError('SMaHT robust depth requires native 1-kb bins')
            observed, expected = number(row['OBSreads']), number(row['EXPreads'])
            if row['inCNV'] != '0' or not all(map(math.isfinite, (observed, expected))):
                continue
            if observed < 0 or expected <= 0:
                continue
            values[key].append(observed / expected)
    for key, row in lookup.items():
        relative = values[key]
        if len(relative) < 2:
            row['depthSE_MAD'] = 'nan'
            continue
        center = statistics.median(relative)
        mad = statistics.median(abs(value - center) for value in relative)
        row['depthSE_MAD'] = str(1.4826 * mad / math.sqrt(len(relative)))
    write_rows(output, ANNOTATED_CALL_FIELDS, rows)

def feature_values(row, tissue):
    return {'chr': row['chr'], 'tissue': tissue,
            'p_telomere': str(int(row['p'] == 'T')),
            'q_telomere': str(int(row['q'] == 'T')),
            'both_telomeres': str(int(row['p'] == 'T' and row['q'] == 'T'))}

def model_priors(model, row, tissue):
    if model is None:
        return [1 / 3] * 3
    if not tissue:
        raise ValueError('A fitted tissue/location prior requires sample tissue metadata')
    if model.get('schema_version') != 1 or model.get('classes') != list(CLASSES):
        raise ValueError('Unsupported prior model schema/classes')
    if len(model.get('intercept', [])) != 3 or len(model.get('coefficients', [])) != 3:
        raise ValueError('Prior model must contain three intercept/coefficient vectors')
    features = feature_values(row, tissue)
    terms = {f'{key}={value}' for key, value in features.items()}
    coefficients = model['coefficients']
    scores = [intercept + sum(weights.get(term, 0.0) for term in terms)
              for intercept, weights in zip(model['intercept'], coefficients)]
    if len(scores) != 3 or not all(map(math.isfinite, scores)):
        raise ValueError('Invalid prior model scores')
    weights = [math.exp(score - max(scores)) for score in scores]
    # Paper regularization: 80% fitted probabilities + 20% uniform.
    return [0.8 * weight / sum(weights) + 0.2 / 3 for weight in weights]

def classify(row, prior):
    b, sb = abs(number(row['bdev'])), number(row['bdevSE'])
    d, sd = number(row['depth']), number(row.get('depthSE_MAD'))
    empty = ('UNCLASSIFIED', 'invalid_or_missing_BAF_depth_or_SE', [math.nan] * 3, math.nan)
    if not all(map(math.isfinite, (b, sb, d, sd))) or not (0 <= b < 0.5 and sb >= 0 and sd > 0):
        return empty
    means = [2 * b / (1 - 2 * b), -2 * b / (1 + 2 * b), 0.0]
    sigmas = [math.hypot(sd, 2 * sb / (1 - 2 * b) ** 2),
              math.hypot(sd, 2 * sb / (1 + 2 * b) ** 2), sd]
    zscores = [(d - mean) / sigma for mean, sigma in zip(means, sigmas)]
    intermediate = means[1] < d < means[0]
    saturated = intermediate and all(abs(z) >= 6 for z in zscores)
    if intermediate:
        zscores = [max(-6, min(6, z)) for z in zscores]
    log_weights = [math.log(p) - math.log(sigma) - z * z / 2
                   for p, sigma, z in zip(prior, sigmas, zscores)]
    weights = [math.exp(value - max(log_weights)) for value in log_weights]
    posterior = [weight / sum(weights) for weight in weights]
    best = max(range(3), key=posterior.__getitem__)
    state = CLASSES[best] if posterior[best] >= 0.99 and not saturated else 'UNCLASSIFIED'
    status = 'posterior_ge_0.99' if state != 'UNCLASSIFIED' else 'ambiguous_posterior'
    # The paper's additional rescue applies to otherwise unclassified events.
    if state == 'UNCLASSIFIED' and b > 0.02 and abs(d) < 0.005:
        state, status = 'CN-LOH', 'high_BAF_near_zero_depth_rescue'
    fractions = {'GAIN': 2 * b / (1 - 2 * b) + d,
                 'LOSS': 2 * b / (1 + 2 * b) - d, 'CN-LOH': 2 * b}
    return state, status, posterior, fractions.get(state, math.nan)

def classify_ukb(row):
    """Upstream assign_event_type and CF rules; no UKB-specific cohort filters."""
    b, d = number(row['bdev']), number(row['depth'])
    missing = ('UNCLASSIFIED', 'invalid_or_missing_BAF_or_depth', [math.nan]*3, math.nan)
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
    return state, status, [math.nan]*3, fraction

def artifact_regions(path):
    result = []
    if path:
        with open(path) as handle:
            for line in handle:
                cells = line.split()
                if not cells or cells[0].startswith('#'):
                    continue
                if len(cells) != 3 or int(cells[1]) < 0 or int(cells[2]) <= int(cells[1]):
                    raise ValueError('Artifact BED must have three columns and valid half-open intervals')
                result.append((cells[0], int(cells[1]), int(cells[2])))
    return result

def postprocess(args):
    fields, rows = read_rows(args.calls)
    if fields not in (CALL_FIELDS, ANNOTATED_CALL_FIELDS):
        raise ValueError('Unexpected native call-table schema')
    do_classify = getattr(args, 'classify_copy_number', True)
    filter_length = getattr(args, 'filter_length', True)
    method = getattr(args, 'classification_method', 'smaht')
    if method not in ('ukb', 'smaht'):
        raise ValueError('Unsupported classification method: '+method)
    model = json.loads(Path(args.prior_model).read_text()) if do_classify and method=='smaht' and args.prior_model else None
    prior_source = (('fitted_tissue_location' if model else 'uniform_exploratory')
                    if do_classify and method=='smaht' else 'not_used')
    artifacts = artifact_regions(args.artifact_bed)
    artifact_rule = getattr(args, 'artifact_rule', 'contained')
    if artifact_rule not in ('contained', 'overlap'):
        raise ValueError('Artifact rule must be contained or overlap')
    retained, audit = [], []
    for row in rows:
        row.setdefault('depthSE_MAD', 'nan')
        if not re.fullmatch(r'chr([1-9]|1[0-9]|2[0-2])', row['chr']):
            raise ValueError('SMaHT autosomal postprocessing cannot classify X/PAR/Y calls')
        start, end = int(row['bpStart']), int(row['bpEnd'])
        if start < 1 or end < start or int(row['length']) != end - start + 1:
            raise ValueError('Invalid one-based inclusive event interval')
        filters = []
        if filter_length and end - start + 1 < 1000000:
            filters.append('length_lt_1Mb')
        if any(chrom == row['chr'] and
               (lo <= start - 1 and end <= hi if artifact_rule == 'contained'
                else start - 1 < hi and end > lo)
               for chrom, lo, hi in artifacts):
            filters.append('supplied_artifact_region')
        if do_classify and method=='ukb':
            state, status, posterior, fraction = classify_ukb(row)
        elif do_classify:
            state, status, posterior, fraction = classify(row, model_priors(model, row, args.tissue))
        else:
            state, status, posterior, fraction = 'NOT_RUN', 'not_requested', [math.nan] * 3, math.nan
        if filters:
            state, status, fraction = 'UNCLASSIFIED', 'filtered', math.nan
        result = dict(row, filter=';'.join(filters) or 'PASS', copy_number_state=state,
                      classification_status=status,
                      prior_source=prior_source, classification_method=method,
                      posterior_GAIN=posterior[0], posterior_LOSS=posterior[1], posterior_CN_LOH=posterior[2],
                      cell_fraction=fraction,
                      cell_fraction_outside_0_1=bool(math.isfinite(fraction) and not 0 <= fraction <= 1),
                      tissue=args.tissue, cohort_calibration=args.calibration)
        audit.append(result)
        if not filters:
            retained.append(result)
    write_rows(args.output, ANNOTATED_CALL_FIELDS + EXTRA_FIELDS, retained)
    write_rows(args.audit, ANNOTATED_CALL_FIELDS + EXTRA_FIELDS, audit)
    qc = dict(paper=PAPER, implementation='project adaptation; author custom scripts not released',
              classification_method=method, classification_source=UKB_CLASSIFIER if method=='ukb' else PAPER,
              n_raw=len(rows), n_retained=len(retained), n_filtered=len(rows) - len(retained),
              states=dict(collections.Counter(row['copy_number_state'] for row in retained)),
              length_filter_enabled=filter_length, copy_number_classification_enabled=do_classify,
              prior_source=prior_source,
              cohort_calibration=args.calibration, artifact_filter_supplied=bool(args.artifact_bed),
              artifact_filter_rule=artifact_rule,
              depthSE='native Poisson standard error, preserved',
              depthSE_MAD='1.4826*MAD(usable_1kb_relative_depth)/sqrt(n)',
              classification_depth_SE_column='depthSE_MAD' if do_classify and method=='smaht' else None,
              classification_scope='copy-number assignment and cell fraction; shared project length/artifact filters; no UKB cohort-specific QC filters',
              sex_chromosomes='existing raw UKB/mLOXY branch; not SMaHT LOX/LOY phenotypes')
    Path(args.qc).write_text(json.dumps(qc, indent=2) + '\n')

root, prior, artifact, tissue = sys.argv[1:]
robust_depth(f"{root}/calls.with_depth.tsv", f"{root}/depth.1kb.tsv", f"{root}/calls.MAD.tsv")
postprocess(SimpleNamespace(
    calls=f"{root}/calls.MAD.tsv", bins=f"{root}/depth.1kb.tsv",
    output=f"{root}/autosomal.calls.tsv", audit=f"{root}/autosomal.audit.tsv",
    qc=f"{root}/classification.json", prior_model=prior, artifact_bed=artifact,
    tissue=tissue, calibration="cohort_fitted", artifact_rule="contained",
    classification_method="smaht", classify_copy_number=True, filter_length=True,
))
