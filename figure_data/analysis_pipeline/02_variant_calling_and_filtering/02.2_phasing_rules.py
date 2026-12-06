#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-only
"""GTOP phasing decisions from prepared quality-passing read counts."""
# SMaHT DAC phasing_step2_phase_mosaic.py, commit a9b95fbab84154d8b71094668e90bce5956101c0.
# https://github.com/smaht-dac/calling-pipelines
MIN_DEPTH = 5
POLICY = 'MOSAIC_PHASED_both_HP_dp_ge5_else_ARTIFACT_confirmed_haploid_exempt_v3'
REASON = 'MOSAIC_PHASED_haplotype_passing_total_depth_below_5'

# ---- 1. SMaHT two-locus classifier and confirmed single-copy mixture ----
def classify_counts(both, germ_only, var_only, neither, ploidy=2):
    """Classify reads covering both the candidate and its germline marker."""
    counts = (both, germ_only, var_only, neither)
    if any(not isinstance(x, int) or x < 0 for x in counts):
        raise ValueError('Phasing counts must be nonnegative integers')
    if ploidy not in (1, 2):
        return 'UNABLE_TO_PHASE'
    # both + var_only are the candidate ALT reads informative for phasing.
    if both + var_only < 2:
        return 'UNABLE_TO_PHASE'
    if ploidy == 1:
        if both > 1 and germ_only > 1 and neither <= 1 and var_only <= 1:
            return 'MOSAIC_PHASED'
        if both > 1 and germ_only <= 1 and neither <= 1 and var_only <= 1:
            return 'GERMLINE'
        return 'ARTIFACT'
    if both > 1 and neither > 1 and var_only <= 1 and germ_only <= 1:
        return 'GERMLINE'
    if both <= 1 and neither <= 1 and var_only > 1 and germ_only > 1:
        return 'GERMLINE'
    if both > 1 and neither > 1 and germ_only > 1 and var_only <= 1:
        return 'MOSAIC_PHASED'
    if both <= 1 and neither > 1 and var_only > 1 and germ_only > 1:
        return 'MOSAIC_PHASED'
    return 'ARTIFACT'

def haploid_label(alt, ref, depth):
    """Single-copy mixture evidence; no heterozygous germline marker is required."""
    if min(alt, ref, depth) < 0 or alt + ref > depth:
        raise ValueError('Invalid haploid passing REF/ALT/depth')
    if alt < 2:
        return 'UNABLE_TO_PHASE'
    return 'MOSAIC_PHASED' if ref >= 2 else 'GERMLINE'

# ---- 2. Both haplotypes need passing total depth >=5, except confirmed haploidy ----
def annotate_depth(row, h1_depth, h2_depth):
    if any(not isinstance(n, int) or n < 0 for n in (h1_depth, h2_depth)):
        raise ValueError('Haplotype passing depths must be nonnegative integers')
    passed = h1_depth >= MIN_DEPTH and h2_depth >= MIN_DEPTH
    row.update(phasing_h1_passing_depth=h1_depth, phasing_h2_passing_depth=h2_depth,
               phasing_min_depth_per_haplotype=MIN_DEPTH,
               phasing_haplotype_depth_pass=str(passed), phasing_haplotype_depth_policy=POLICY)
    return passed

def classify_depth(row, label, h1_depth, h2_depth, ploidy):
    passed = annotate_depth(row, h1_depth, h2_depth)
    exempt = label == 'MOSAIC_PHASED' and str(ploidy) == '1'
    applies = label == 'MOSAIC_PHASED' and not exempt
    row.update(phasing_class_before_depth_gate=label,
               phasing_haplotype_depth_filter_applied=str(applies),
               phasing_haplotype_depth_exempt=str(exempt),
               phasing_haplotype_depth_exemption_reason='confirmed_single_copy_ploidy_1' if exempt else 'NA',
               phasing_haplotype_depth_filter_reason=REASON if applies and not passed else 'NA')
    return 'ARTIFACT' if applies and not passed else label

# ---- 3. DSA: preserve native/homolog and unphased fallback decisions ----
def count(row, key):
    value = 0 if row[key] == 'NA' else int(row[key])
    if value < 0:
        raise ValueError('Negative read count: '+key)
    return value

def classify_dsa(row):
    if row['is_recurrent_error'] not in ('True', 'False'):
        raise ValueError('Invalid recurrent-error annotation')
    for hap in ('h1', 'h2'):
        dp, ref, alt = [count(row, 'hifi_'+hap+'_'+key) for key in ('dp', 'ref', 'alt')]
        if ref+alt > dp:
            raise ValueError('DSA REF/ALT counts exceed haplotype depth')
    both, germ, var, none = [count(row, key) for key in
        ('hifi_h2_alt', 'hifi_h2_ref', 'hifi_h1_alt', 'hifi_h1_ref')]
    ploidy = int(row['ploidy']) if str(row.get('ploidy')) in ('0', '1', '2') else None
    if ploidy == 0:
        raise ValueError('Zero-copy candidate must be excluded during coordinate preparation')
    h1_depth, h2_depth = count(row, 'hifi_h1_dp'), count(row, 'hifi_h2_dp')
    annotate_depth(row, h1_depth, h2_depth)
    label = classify_counts(both, germ, var, none, ploidy=ploidy)
    reason = 'NA'
    if row.get('force_unphased_no_homolog') == 'True':
        classify_depth(row, 'UNABLE_TO_PHASE', h1_depth, h2_depth, ploidy)
        row.update(PB_PHASING='UNABLE_TO_PHASE', phasing_mode='dsa_remap',
                   phasing_unassessed_reason=(row['unphased_fallback_reason']
                       if row.get('unphased_fallback_reason') not in (None,'','NA') else 'no_HAL_homolog_native_only'),
                   phasing_mutant_haplotype='NA', hifi_alt_spanning_reads=0,
                   case_both=both, case_germ_only=germ, case_var_only=var, case_none=none)
        return 'UNABLE_TO_PHASE'
    if ploidy == 1:
        alt, ref, depth = [count(row, 'hifi_passed_'+key) for key in ('alt', 'ref', 'dp')]
        label = haploid_label(alt, ref, depth)
        label = classify_depth(row, label, h1_depth, h2_depth, ploidy)
        row.update(PB_PHASING=label, phasing_mode='haploid_site',
                   phasing_unassessed_reason='NA' if alt >= 2 else 'candidate_ALT_reads_below_2',
                   phasing_mutant_haplotype='single_copy' if label == 'MOSAIC_PHASED' else 'NA', hifi_alt_spanning_reads=alt,
                   case_both=alt, case_germ_only=ref, case_var_only=0, case_none=0)
        return label
    # No paired homolog evidence cannot establish a diploid phase pattern.
    if ploidy is None:
        label, reason = 'UNABLE_TO_PHASE', row.get('ploidy_basis', 'ploidy_unresolved')
    elif ploidy == 0:
        raise ValueError('Zero-copy candidate must be excluded during coordinate preparation')
    elif row.get('homolog_chrom', 'NA') in ('NA', '', '.'):
        label, reason = 'UNABLE_TO_PHASE', 'no_homolog_target'
    elif both+var < 2:
        reason = 'candidate_ALT_haplotype_assigned_reads_below_2'
    label = classify_depth(row, label, h1_depth, h2_depth, ploidy)
    mutant = ('h2' if both > var else 'h1') if label == 'MOSAIC_PHASED' else 'NA'
    row.update(PB_PHASING=label, phasing_mode='dsa_remap',
               phasing_unassessed_reason=reason, phasing_mutant_haplotype=mutant,
               hifi_alt_spanning_reads=both+var,
               case_both=both, case_germ_only=germ, case_var_only=var, case_none=none)
    return label

# ---- 4. Public references: HP/PS or nearest-marker joint counts ----
def classify_linear(row):
    ploidy = int(row['ploidy']) if str(row['ploidy']) in ('0', '1', '2') else None
    both, germ, var, none = [count(row, key) for key in
                            ('case_both', 'case_germ_only', 'case_var_only', 'case_none')]
    label = classify_counts(both, germ, var, none, ploidy=ploidy)
    if ploidy == 1:
        alt, ref, depth = [count(row, key) for key in
                           ('hifi_alt_reads', 'hifi_ref_reads', 'hifi_passed_depth')]
        label = haploid_label(alt, ref, depth)
        row.update(case_both=alt, case_germ_only=ref, case_var_only=0, case_none=0,
                   phasing_mode='haploid_site')
    label = classify_depth(row, label, count(row, 'hifi_h1_dp'),
                           count(row, 'hifi_h2_dp'), ploidy)
    row['PB_PHASING'] = label
    return label
