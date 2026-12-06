#!/usr/bin/env python3
"""Export observed GT/PS to tissue samples; adapt sex ploidy without genotype imputation."""
import csv
import math
import importlib.util
from pathlib import Path
import re
import subprocess
import sys

spec = importlib.util.spec_from_file_location("hybrid_core", Path(__file__).with_name("03.4_hybrid_phasing.py"))
core = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = core
spec.loader.exec_module(core)

def par(chrom, pos):
    return 10001 <= pos <= 2781479 or (
        155701383 <= pos <= 156030895 if chrom == "chrX" else 56887903 <= pos <= 57217415)

def sex_records(source, sex, donor, minimum_gq, output):
    vcf = core.VCF(source, donor)
    rows = []
    position_counts = core.collections.Counter(r.pos for r in vcf.records.values())
    for row in vcf.records.values():
        if position_counts[row.pos] != 1 or not core.biallelic(row):
            continue
        r = row.copy(); r.unphase()
        alleles, gq, chrom = r.alleles, r.fmt.get("GQ", "."), r.key[0]
        passed = r.fields[6] in ("PASS", ".") and gq != "." and math.isfinite(float(gq)) and float(gq) >= minimum_gq
        passed &= len(alleles) in (1, 2) and all(x in (0, 1) for x in alleles)
        if not passed or (chrom == "chrY" and (sex == "F" or par(chrom, r.pos))):
            r.fmt = {"GT": "./.", "PS": "."}
        elif sex == "M" and not par(chrom, r.pos):
            r.fmt = {"GT": f"{alleles[0]}/{alleles[0]}" if len(set(alleles)) == 1 else "./.", "PS": "."}
        else:
            r.fmt = {"GT": "/".join(map(str, alleles)) if len(alleles) == 2 else "./.", "PS": "."}
        rows.append(r)
    core.write_vcf(output, vcf, rows, donor)

if sys.argv[1] == "sex":
    source, sex, donor, minimum_gq, output = sys.argv[2:]
    sex_records(source, sex, donor, float(minimum_gq), output)

elif sys.argv[1] == "overlay":
    source, par1, par2, output = sys.argv[2:]
    original = core.VCF(source)
    corrected = {r.key: r for path in (par1, par2) for r in core.VCF(path).records.values()}
    rows = []
    for key, r in original.records.items():
        c = corrected.get(key)
        if c and c.orientation is not None:
            # Only transfer phase to a genotype-concordant observed PAR allele.
            if sorted(r.alleles, key=str) == sorted(c.alleles, key=str):
                r = c.copy()
        rows.append(r)
    core.write_vcf(output, original, rows)

elif sys.argv[1] == "tissues":
    metadata, source, output = sys.argv[2:]
    samples = [r for r in csv.DictReader(open(metadata), delimiter="\t") if r["sample"] != "BK161-0378"]
    process = subprocess.Popen(["bcftools", "view", "-Ov", source], stdout=subprocess.PIPE, text=True)
    with open(output, "w") as handle:
        for line in process.stdout:
            if line.startswith("##"):
                if not line.startswith(("##INFO=", "##FORMAT=")):
                    handle.write(line)
            elif line.startswith("#CHROM"):
                donors = line.rstrip().split("\t")[9:]
                indices = [donors.index(r["donor"]) for r in samples]
                handle.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Observed genotype with corrected phase">\n')
                handle.write('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Original read-backed phase set">\n')
                handle.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Placeholder; re-extract from matching tissue BAM">\n')
                handle.write("\t".join(line.rstrip().split("\t")[:9] + [r["sample"] for r in samples]) + "\n")
            else:
                fields = line.rstrip().split("\t")
                keys = fields[8].split(":")
                cells = [dict(zip(keys, value.split(":"))) for value in fields[9:]]
                values = [f"{cells[i].get('GT', './.')}:{cells[i].get('PS', '.')}:.,." for i in indices]
                fields[7:9] = [".", "GT:PS:AD"]
                handle.write("\t".join(fields[:9] + values) + "\n")
    process.stdout.close()
    if process.wait():
        raise RuntimeError("Cannot read donor phase BCF")
