"""Intersect full PASS SNV calls within one sample and attach read-position and strand evidence."""
import argparse
from collections import defaultdict
import os
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

KEY = ["sample", "CHROM", "POS", "REF", "ALT"]
STRANDS = ["REF_FWD", "REF_REV", "ALT_FWD", "ALT_REV"]
FISHER_COLUMNS = ["Fisher_status", "OR", "CI_low", "CI_high", "Fisher_p"]


def run(args):
    return subprocess.check_output([str(a) for a in args], text=True, encoding="utf-8")


def ints(field, n):
    items = field.split(",")
    if len(items) != n or not all(x.isdigit() for x in items):
        return ["NA"] * n
    return items


def normalize(vcf, reference, bcftools, tmp):
    """Let bcftools split complex alleles; save the exact source-ALT index for annotations."""
    sample_names = run([bcftools, "query", "-l", vcf]).splitlines()
    if len(sample_names) != 1:
        raise ValueError(f"Expected a single-sample VCF in {vcf}")
    fmt = r"%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/AS_FilterStatus\t%INFO/MPOS\t%INFO/AS_SB_TABLE[\t%AF\t%DP\t%AD\t%SB]\n"
    text = run([bcftools, "query", "-u", "-f", fmt, vcf])
    src = tmp/"source_alleles.vcf"
    sources = []
    with src.open("w", encoding="ascii", newline="\n") as out:
        print("##fileformat=VCFv4.2", "##contig=<ID=chrM,length=16569>",
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO", sep="\n", file=out)
        for row in text.splitlines():
            chrom, p, ref, alts, filt, asf, mpos, as_sb, af, dp, ad, sb = row.split("\t")
            alleles, allele_status = alts.split(","), asf.split("|")
            n = len(alleles)
            mpos_vals, ad_vals = ints(mpos, n), ints(ad, n+1)
            af_vals, blocks = af.split(","), as_sb.split("|")
            for i, alt in enumerate(alleles):
                if not alt or any(b not in "ACGTN" for b in alt+ref):
                    continue
                key = chrom, p, ref, alt
                status = allele_status[i] if len(allele_status) == n else "."
                counts = ["NA"] * 4
                if len(blocks) == n+1:
                    counts = ints(blocks[0],2) + ints(blocks[i+1],2)
                if "NA" in counts and n == 1:
                    counts = ints(sb,4)
                measures = [af_vals[i] if len(af_vals) == n and af_vals[i] != "." else "NA",
                            dp if dp.isdigit() else "NA", ad_vals[i+1], mpos_vals[i], *counts]
                print(chrom, p, len(sources), ref, alt, ".", ".", ".", sep="\t", file=out)
                sources.append((key, filt, status, measures))
    # Input here is already biallelic with original REF/ALT, exactly as after norm -N -m -any.
    bcf = tmp/"normalized.bcf"
    subprocess.run([str(bcftools), "norm", "-f", str(reference), "-c", "e", "-a",
                    "--atom-overlaps", ".", "-Ob", "-o", str(bcf), str(src)], check=True)
    index = defaultdict(set)
    for line in run([bcftools, "query", "-f", r"%CHROM\t%POS\t%REF\t%ALT\t%ID\n", bcf]).splitlines():
        chrom, pos, ref, alt, ident = line.split("\t")
        index[chrom,pos,ref,alt].add(int(ident))
    return sources, index


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path, columns=None):
    return pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False, usecols=columns)


def numbers(d, columns, integer=False):
    for c in columns:
        d[c] = pd.to_numeric(d[c], errors='raise')
        require(d[c].notna().all() and np.isfinite(d[c]).all(), 'Missing/invalid number: ' + c)
        if integer:
            require(d[c].ge(0).all() and d[c].mod(1).eq(0).all(), 'Invalid count: ' + c)
            d[c] = d[c].astype('int64')


def canonical(d):
    return d.CHROM.eq('chrM') & d.POS.between(1, 16569) & d.POS.ne(3107) & \
        d.REF.isin(list('ACGT')) & d.ALT.isin(list('ACGT')) & d.REF.ne(d.ALT)


def positive_pass(d, caller):
    numbers(d, ['AF'])
    numbers(d, ['DP', 'ALT_AD'], integer=True)
    require(d.AF.between(0, 1).all() and d.ALT_AD.le(d.DP).all(), caller + ': invalid AF/counts')
    require(not d.duplicated(KEY).any(), caller + ': duplicate sample-SNV keys')
    # Tissue sharing is assessed before heteroplasmy and three-read thresholds.
    d = d.loc[d.AF.gt(0) & d.DP.gt(0) & d.ALT_AD.gt(0), KEY + ['AF', 'DP', 'ALT_AD']]
    return d.rename(columns={x: caller + '_' + x for x in ['AF', 'DP', 'ALT_AD']})


def mutserve_pass(result, sample, positions):
    """Recover native PASS alleles and allele-specific depths from Mutserve text output."""
    calls = read(result / 'call/calls.txt', ['ID', 'Filter', 'Pos', 'Ref', 'Variant', 'MajorBase', 'MinorBase', 'Type'])
    calls = calls.loc[calls.Filter.eq('PASS') & calls.Type.isin(['1', '2'])
                      & calls.Pos.isin({str(p) for p in positions})]
    d = calls.melt(id_vars=['ID', 'Pos', 'Ref'], value_vars=['Variant', 'MajorBase', 'MinorBase'], value_name='ALT')
    d = d.rename(columns={'Pos': 'POS', 'Ref': 'REF'})
    d['sample'], d['CHROM'] = sample, 'chrM'
    numbers(d, ['POS'], integer=True)
    d = d.loc[canonical(d)].drop_duplicates(['ID', 'POS', 'REF', 'ALT'])
    rawcols = ['SAMPLE', 'POS', 'REF', 'COV-FWD', 'COV-REV', 'COV-TOTAL'] + ['%' + b for b in 'ACGTacgt']
    raw = read(result / 'call/calls_raw.txt', rawcols).rename(columns={'SAMPLE': 'ID', 'REF': 'raw_REF'})
    numbers(raw, ['POS', 'COV-FWD', 'COV-REV', 'COV-TOTAL'], integer=True)
    require(raw.ID.nunique() <= 1 and set(calls.ID).issubset(set(raw.ID)), 'Native sample IDs disagree: ' + sample)
    raw = raw.loc[raw.POS.isin(positions)]
    d = d.merge(raw, on=['ID', 'POS'], how='left', validate='many_to_one')
    require(d.raw_REF.notna().all() and d.REF.eq(d.raw_REF).all(), 'Native TXT/raw mismatch: ' + sample)
    require(d['COV-TOTAL'].eq(d['COV-FWD'] + d['COV-REV']).all(), 'Raw depth mismatch: ' + sample)
    d['ALT_AD'] = 0
    for strand, case in [('FWD', str.upper), ('REV', str.lower)]:
        for base in 'ACGT':
            mask = d.ALT.eq(base)
            fraction = pd.to_numeric(d.loc[mask, '%' + case(base)], errors='raise')
            count = fraction * d.loc[mask, 'COV-' + strand]
            require(fraction.between(0, 1).all() and count.sub(count.round()).abs().le(.001).all(),
                    'Cannot recover integer raw support: ' + sample)
            d.loc[mask, 'ALT_AD'] += count.round().astype('int64')
    d['DP'] = d['COV-TOTAL']
    d['AF'] = d.ALT_AD / d.DP
    return positive_pass(d, 'Mutserve')


def positive_mutect2(sample, vcf, reference, bcftools, work):
    sources, index = normalize(vcf, reference, bcftools, work)
    rows = []
    for key, source_ids in index.items():
        chrom, pos, ref, alt = key
        if chrom != "chrM" or not 1 <= int(pos) <= 16569 or pos == "3107":
            continue
        if ref not in ("A", "C", "G", "T") or alt not in ("A", "C", "G", "T") or ref == alt:
            continue
        for i in source_ids:
            _, site_filter, allele_filter, _ = sources[i]
            if site_filter == "PASS" and allele_filter in ("", "."):
                raise ValueError(f"{sample} {key}: missing allele-specific filter status")
        passing = [i for i in source_ids if sources[i][1] == "PASS" and sources[i][2] in ("SITE", "PASS")]
        if len(passing) > 1:
            raise ValueError(f"{sample} {key}: ambiguous PASS source allele")
        if passing:
            source, _, _, measures = sources[passing[0]]
            af, dp, ad, mpos, *strands = measures
            status = "MATCHED_SOURCE_SNV"
            if source != key:
                status = "COMPLEX_SOURCE"
                mpos, strands = None, [None] * 4
            rows.append([sample, chrom, int(pos), ref, alt, af, dp, ad,
                         ":".join(source), status, mpos, *strands])

    annotations = ["Mutect2_SOURCE_VARIANT", "Mutect2_annotation_status", "MPOS", *STRANDS]
    table = pd.DataFrame(rows, columns=[*KEY, "AF", "DP", "ALT_AD", *annotations])
    table["POS"] = table.POS.astype("int64")
    positive = positive_pass(table, "Mutect2")
    return positive.merge(table[KEY + annotations], on=KEY, validate="one_to_one")


def annotate_qc(table, work, rscript):
    table = table.copy().reset_index(drop=True)
    for c in ["MPOS", *STRANDS]:
        table[c] = pd.to_numeric(table[c].replace("NA", None), errors="raise").astype("Int64")
    table["MPOS_lt4"] = "UNKNOWN"
    table.loc[table.MPOS.lt(4), "MPOS_lt4"] = "FAIL"
    table.loc[table.MPOS.ge(4), "MPOS_lt4"] = "PASS"
    table["Strand_Aging_code"] = "UNKNOWN"
    if table.empty:
        return table.reindex(columns=[*table.columns, *FISHER_COLUMNS])

    # Use the exact conditional odds-ratio confidence interval from R.
    counts, stats = work / "strand.tsv", work / "fisher.tsv"
    table[STRANDS].to_csv(counts, sep="\t", index_label="row_id", na_rep="NA")
    subprocess.run([str(rscript), "--vanilla", Path(__file__).with_name("strand_bias.R"),
                    counts, stats], check=True)
    result = pd.read_csv(stats, sep="\t").set_index("row_id")
    if not result.index.equals(table.index):
        raise ValueError("Fisher results do not match input records")
    table = table.join(result[FISHER_COLUMNS])
    table.loc[table.Mutect2_AF.ge(0.5), "Strand_Aging_code"] = "PASS"
    tested = table.Mutect2_AF.lt(0.5) & table.Fisher_status.eq("OK")
    imbalanced = table.CI_high.lt(2**-0.5) | table.CI_low.gt(2**0.5)
    table.loc[tested, "Strand_Aging_code"] = "PASS"
    table.loc[tested & imbalanced, "Strand_Aging_code"] = "FAIL"
    return table



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sample")
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("--reference", type=Path, required=True, help="Standard chrM FASTA")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.sample):
        parser.error("Use a filename-safe sample identifier.")
    sample_dir = args.run_dir / "samples" / args.sample
    vcf = sample_dir / "mutect2" / (args.sample + ".final.vcf.gz")
    dest = args.run_dir / "evidence" / (args.sample + ".tsv.gz")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as tmp:
        work = Path(tmp)
        m2 = positive_mutect2(args.sample, vcf, args.reference, os.getenv("BCFTOOLS", "bcftools"), work)
        ms = mutserve_pass(sample_dir / "mutserve", args.sample, set(m2.POS))
        shared = m2.merge(ms, on=KEY, how="inner", validate="one_to_one")
        result = annotate_qc(shared, work, os.getenv("RSCRIPT", "Rscript")).sort_values(KEY)
        staged = work / dest.name
        result.to_csv(staged, sep="\t", index=False, na_rep="NA")
        staged.replace(dest)
    print(f"{args.sample}: {len(result)} full dual-PASS sample-SNV pairs")


if __name__ == "__main__":
    main()
