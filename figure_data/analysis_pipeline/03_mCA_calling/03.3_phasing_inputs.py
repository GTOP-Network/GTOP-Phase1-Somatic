#!/usr/bin/env python3
"""Select donors, clean normalized variants and prepare Beagle reference GTs."""
import argparse
import csv
import importlib.util
import math
from pathlib import Path
import re
import sys

spec = importlib.util.spec_from_file_location("hybrid_core", Path(__file__).with_name("03.4_hybrid_phasing.py"))
core = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = core
spec.loader.exec_module(core)

parser = argparse.ArgumentParser()
parser.add_argument("mode", choices=["samples", "reference", "clean", "donor-observed"])
parser.add_argument("paths", nargs="*")
args = parser.parse_args()

if args.mode == "samples":
    # Explicit mapping: sample, donor, sex, whatshap_vcf, whatshap_sample.
    source, output = args.paths
    rows = [r for r in csv.DictReader(open(source), delimiter="\t") if r["sample"] != "BK161-0378"]
    donors = {}
    for row in rows:
        row["sex"] = {"female": "F", "male": "M", "f": "F", "m": "M"}[row["sex"].lower()]
        info = {k: row[k] for k in ["donor", "sex", "whatshap_vcf", "whatshap_sample"]}
        if row["donor"] in donors and donors[row["donor"]] != info:
            raise ValueError("Conflicting donor phasing metadata")
        donors[row["donor"]] = info
    for group, sex in [("all", None), ("female", "F"), ("male", "M")]:
        with open(f"{output}/{group}.donors.list", "w") as handle:
            handle.write("".join(d + "\n" for d, row in donors.items() if sex is None or row["sex"] == sex))
    with open(f"{output}/donors.tsv", "w") as handle:
        writer = csv.DictWriter(handle, ["donor", "sex", "whatshap_vcf", "whatshap_sample"], delimiter="\t")
        writer.writeheader(); writer.writerows(donors.values())

elif args.mode == "reference":
    # Whole-X reference retains both sexes; haploid non-PAR GTs are diploid encoded.
    for line in sys.stdin:
        if line.startswith("#"):
            sys.stdout.write(line); continue
        fields = line.rstrip("\n").split("\t")
        gt_index = fields[8].split(":").index("GT")
        for i in range(9, len(fields)):
            cell = fields[i].split(":")
            alleles = re.split(r"[/|]", cell[gt_index])
            if "." in alleles:
                raise ValueError("Reference panel contains missing GT")
            if len(alleles) == 1:
                cell[gt_index] = "|".join(alleles * 2)
            elif len(set(alleles)) == 1:
                cell[gt_index] = "|".join(alleles)
            elif "|" not in cell[gt_index]:
                raise ValueError("Reference heterozygote is unphased")
            fields[i] = ":".join(cell)
        sys.stdout.write("\t".join(fields) + "\n")

elif args.mode == "clean":
    source, output, *rename = args.paths
    core.clean_variant_vcf(source, output, rename=rename[0] if rename else None)

elif args.mode == "donor-observed":
    source, donor, minimum_gq, output = args.paths
    v = core.VCF(source, donor)
    rows = []
    position_counts = core.collections.Counter(r.pos for r in v.records.values())
    for original in v.records.values():
        r = original.copy()
        gq = r.fmt.get("GQ", ".")
        r.unphase()
        if (position_counts[r.pos] != 1 or not core.biallelic(r) or
                r.fields[6] not in ("PASS", ".") or gq == "." or
                not math.isfinite(float(gq)) or float(gq) < float(minimum_gq)):
            continue
        if len(r.alleles) != 2 or any(a not in (0, 1) for a in r.alleles):
            continue
        rows.append(r)
    core.write_vcf(output, v, rows, donor)

