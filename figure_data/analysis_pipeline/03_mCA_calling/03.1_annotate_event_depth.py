#!/usr/bin/env python3
import csv
import sys
from pathlib import Path

root, sex_file = Path(sys.argv[1]), sys.argv[2]
with open(root / "raw_hmm.calls.tsv") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    fields, rows = reader.fieldnames, list(reader)
sex = dict(line.split()[:2] for line in open(sex_file) if line.strip())
depth = {}
if rows:
    with open(root / "depth.tsv") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            key = tuple(row[c] for c in ("ID", "chr", "bpStart", "bpEnd"))
            values = list(row.values())
            depth[key] = values[4:6]
for row in rows:
    key = tuple(row[c] for c in ("ID", "chr", "bpStart", "bpEnd"))
    row["depth"], row["depthSE"] = depth.get(key, ("nan", "nan"))
    row["sex"] = sex.get(row["ID"], "U")
with open(root / "calls.with_depth.tsv", "w") as handle:
    writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
