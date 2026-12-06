#!/usr/bin/env python3
"""Joint SNV+INDEL BH using one minimum effective-ALT P per genomic variant."""
import csv
import json
import math
from collections import Counter
from pathlib import Path

REGIONS=('satellite','segdup','repeat')
POLICY='minimum effective-ALT context p per genomic variant; joint SNV+INDEL BH within donor x reference x repeat_class; raw p < threshold before BH'


# ---- 1. Variant identity and exact BH after the raw P-value filter ----
def variant_key(row):
    return (row['chrom'],int(row['pos']),row['ref'].upper(),row['alt'].upper())


def variant_class(row):
    return 'SNV' if len(row['ref'])==len(row['alt'])==1 else 'INDEL'


def bh(values):
    if any(not math.isfinite(p) or not 0<=p<=1 for p in values):raise ValueError('Invalid P value')
    order=sorted(range(len(values)),key=values.__getitem__);q=[1.]*len(values);running=1.
    for rank in range(len(values),0,-1):
        index=order[rank-1];running=min(running,values[index]*len(values)/rank);q[index]=running
    return q


def numeric_p(row):
    value=row.get('hprc_empirical_p','NA')
    if value in ('','NA'):return None
    result=float(value)
    if not math.isfinite(result) or not 0<=result<=1:raise ValueError('Invalid empirical P')
    return result


# ---- 2. Pool variant hypotheses, retaining original rows and direct pass/fail rules ----
def adjust(snv_rows,indel_rows,donor,reference,fdr,empirical_p=.1):
    if not 0<empirical_p<=1:raise ValueError("Invalid raw P threshold")
    if not 0<fdr<1:raise ValueError('Invalid FDR threshold')
    tables={'SNV':snv_rows,'INDEL':indel_rows};hypotheses={r:{} for r in REGIONS};seen={}
    old_retained={kind:len({variant_key(r) for r in rows if r['hprc_status'].startswith('PASS')}) for kind,rows in tables.items()}
    for kind,rows in tables.items():
        for row in rows:
            if variant_class(row)!=kind:raise ValueError('Wrong variant class in '+kind+' input')
            if kind == 'INDEL' and any(str(row.get(field, 'False')).lower() in ('true', '1')
                                      for field in ('flipped_alleles', 'hprc_requires_postflip_gnomad')):
                raise ValueError('Indel flipping is disabled; regenerate raw P values from native input alleles')
            key=variant_key(row);p=numeric_p(row);region=row['hprc_region']
            eligibility=(region,p is not None)
            if key in seen and seen[key]!=eligibility:raise ValueError('Conflicting BH eligibility for the same variant')
            seen[key]=eligibility
            if p is None:
                row['hprc_empirical_q']='NA';continue
            if region not in REGIONS:raise ValueError('Numeric P outside repeat BH regions')
            if row['hprc_status'] not in ('PASS_repeat','FAIL_repeat','PENDING_joint_BH'):raise ValueError('Unexpected empirical-test status')
            item=hypotheses[region].setdefault(key,dict(p=p,rows=[],kind=kind))
            item['p']=min(item['p'],p);item['rows'].append(row)
    tests=[];raw_sizes={region:len(items) for region,items in hypotheses.items()};sizes=dict(raw_sizes)
    for region,items in hypotheses.items():
        keys=[key for key in items if items[key]['p'] < empirical_p]
        sizes[region]=len(keys);eligible=set(keys)
        for key,item in items.items():
            if key not in eligible:
                for row in item['rows']:
                    row.update(hprc_empirical_p=str(item['p']),hprc_empirical_q='NA',hprc_status='FAIL_repeat_raw_p',
                        hprc_bh_family='|'.join((donor,reference,region,'SNV+INDEL')),hprc_bh_n=str(sizes[region]))
        corrected=bh([items[key]['p'] for key in keys])
        for key,q in zip(keys,corrected):
            item=items[key]
            for row in item['rows']:
                row.update(hprc_empirical_p=str(item['p']),hprc_empirical_q=str(q),
                    hprc_status='PASS_repeat' if q<fdr else 'FAIL_repeat',
                    hprc_bh_family='|'.join((donor,reference,region,'SNV+INDEL')),hprc_bh_n=str(sizes[region]))
            tests.append(dict(donor=donor,reference=reference,region=region,chrom=key[0],pos=key[1],ref=key[2],alt=key[3],
                variant_class=item['kind'],p=item['p'],q=q,source_rows=len(item['rows'])))
    counts={}
    for kind,rows in tables.items():
        counts[kind]=dict(input_rows=len(rows),input_unique=len({variant_key(r) for r in rows}),
            retained_rows=sum(r['hprc_status'].startswith('PASS') for r in rows),
            retained_unique=len({variant_key(r) for r in rows if r['hprc_status'].startswith('PASS')}),previous_retained_unique=old_retained[kind],
            status_counts=dict(Counter(r['hprc_status'] for r in rows)))
        counts[kind]['retained_change']=counts[kind]['retained_unique']-counts[kind]['previous_retained_unique']
    return dict(donor=donor,reference=reference,fdr=fdr,policy=POLICY,indel_flip_policy='disabled',empirical_p=empirical_p,empirical_p_prefilter=True,raw_family_sizes=raw_sizes,family_sizes=sizes,
        empirical_unique_variants=sum(sizes.values()),counts=counts,tests=tests)


DSA_POLICY='DSA joint SNV+INDEL BH after raw P prefilter; CHM13/GRCh38 use donor x region DSA midpoint of max P with q<FDR and min P with q>=FDR; no target-reference BH'


def dsa_midpoint_cutoffs(tests,fdr=.05):
    result={}
    for region in REGIONS:
        pairs=[(float(t['p']),float(t['q'])) for t in tests if t['region']==region]
        if any(not math.isfinite(p) or not math.isfinite(q) or not 0<=p<=1 or not 0<=q<=1 for p,q in pairs):raise ValueError('Invalid DSA test value')
        passed=[p for p,q in pairs if q<fdr];failed=[p for p,q in pairs if q>=fdr]
        if not passed or not failed:raise ValueError('DSA midpoint needs both accepted and rejected tests: '+region)
        low=max(passed);high=min(failed)
        if not low<high:raise ValueError('DSA accepted/rejected P boundaries overlap')
        result[region]=dict(max_p_q_lt_fdr=low,min_p_q_ge_fdr=high,cutoff=low+(high-low)/2,comparison='p < cutoff',fdr=fdr,accepted=len(passed),rejected=len(failed))
    return result


def apply_dsa_cutoffs(snv_rows,indel_rows,donor,reference,cutoffs,fdr=.05,empirical_p=.1):
    if reference not in ('CHM13','GRCh38'):raise ValueError('DSA transfer requires CHM13 or GRCh38')
    if set(cutoffs)!=set(REGIONS):raise ValueError('Missing DSA region cutoff')
    for region,item in cutoffs.items():
        lo=item['max_p_q_lt_fdr'];hi=item['min_p_q_ge_fdr'];c=item['cutoff']
        if not 0<=lo<c<hi<empirical_p or item['fdr']!=fdr:raise ValueError('Incompatible DSA cutoff')
    tables={'SNV':snv_rows,'INDEL':indel_rows};hypotheses={r:{} for r in REGIONS};seen={}
    before={k:len({variant_key(r) for r in rows if r['hprc_status'].startswith('PASS')}) for k,rows in tables.items()}
    for kind,rows in tables.items():
        for row in rows:
            if variant_class(row)!=kind:raise ValueError('Wrong variant class')
            if kind=='INDEL' and any(str(row.get(k,'False')).lower() in ('true','1') for k in ('flipped_alleles','hprc_requires_postflip_gnomad')):raise ValueError('Indel flipping is disabled')
            p=numeric_p(row);region=row['hprc_region'];key=variant_key(row);eligibility=(region,p is not None)
            if key in seen and seen[key]!=eligibility:raise ValueError('Conflicting eligibility')
            seen[key]=eligibility;row['hprc_empirical_q']='NA'
            if p is None:continue
            if region not in REGIONS or row['hprc_status'] not in ('PASS_repeat','FAIL_repeat','FAIL_repeat_raw_p','PENDING_joint_BH'):raise ValueError('Unexpected empirical-test status')
            item=hypotheses[region].setdefault(key,dict(p=p,rows=[],kind=kind));item['p']=min(item['p'],p);item['rows'].append(row)
    tests=[]
    for region,items in hypotheses.items():
        cutoff=cutoffs[region]['cutoff']
        for key,item in items.items():
            p=item['p'];status='FAIL_repeat_raw_p' if p>=empirical_p else ('PASS_repeat' if p<cutoff else 'FAIL_repeat_DSA_cutoff')
            for row in item['rows']:
                row.update(hprc_empirical_p=str(p),hprc_status=status,hprc_dsa_p_cutoff=str(cutoff),hprc_threshold_reference='DSA',hprc_bh_family='|'.join((donor,'DSA',region,'SNV+INDEL')),hprc_bh_n=str(cutoffs[region]['accepted']+cutoffs[region]['rejected']))
            tests.append(dict(donor=donor,reference=reference,region=region,chrom=key[0],pos=key[1],ref=key[2],alt=key[3],variant_class=item['kind'],p=p,q='NA',source_rows=len(item['rows'])))
    counts={}
    for kind,rows in tables.items():
        retained={variant_key(r) for r in rows if r['hprc_status'].startswith('PASS')}
        counts[kind]=dict(input_rows=len(rows),input_unique=len({variant_key(r) for r in rows}),retained_rows=sum(r['hprc_status'].startswith('PASS') for r in rows),retained_unique=len(retained),previous_retained_unique=before[kind],retained_change=len(retained)-before[kind],status_counts=dict(Counter(r['hprc_status'] for r in rows)))
    sizes={region:sum(i['p']<empirical_p for i in items.values()) for region,items in hypotheses.items()}
    return dict(donor=donor,reference=reference,fdr=fdr,policy=DSA_POLICY,indel_flip_policy='disabled',empirical_p=empirical_p,empirical_p_prefilter=True,family_sizes=sizes,raw_family_sizes={r:len(x) for r,x in hypotheses.items()},counts=counts,tests=tests,dsa_cutoffs=cutoffs,threshold_reference='DSA',target_reference_bh=False)


