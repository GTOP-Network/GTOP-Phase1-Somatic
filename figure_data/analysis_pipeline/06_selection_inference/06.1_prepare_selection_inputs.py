#!/usr/bin/env python3
import sys
import numpy as np
import pandas as pd

source, depth_file, out = sys.argv[1:]
d = pd.read_csv(source)
d["sample"] = d["sample"].str.replace(r"\.hap[12]$", "", regex=True)
d = d[(d["sample"] != "BK161-0378") &
      d["mutation_origin_detail"].str.contains("share|hg38", na=False)].copy()
d["row_order"] = np.arange(len(d))
hg = ["hg38_chr", "hg38_pos", "hg38_ref", "hg38_alt"]
ds = ["dsa_contig", "dsa_pos", "dsa_ref", "dsa_alt"]
for columns, key in [(hg, "hg38_key"), (ds, "dsa_key")]:
    d[key] = pd.NA
    valid = d[columns].notna().all(axis=1)
    block = d.loc[valid, columns].copy()
    block[columns[1]] = block[columns[1]].astype(int)
    d.loc[valid, key] = block.astype(str).agg("_".join, axis=1)
d["mutation_key"] = d["hg38_key"].fillna(d["dsa_key"])
d["dsa_vaf"] = pd.to_numeric(d["dsa_vaf"], errors="coerce")
d["hg38_vaf"] = pd.to_numeric(d["hg38_vaf"], errors="coerce")
ds_valid = d["dsa_vaf"].between(0, 1, inclusive="right")
hg_valid = d["hg38_vaf"].between(0, 1, inclusive="right")
d["priority"] = np.select([
    ds_valid & d["profile_source_haplotype"].eq("hap1"),
    ds_valid & d["profile_source_haplotype"].eq("hap2"), hg_valid], [1, 2, 3], default=4)
d["VAF"] = np.where(d["priority"].isin([1, 2]), d["dsa_vaf"], d["hg38_vaf"])
d.loc[d["priority"].eq(4), "VAF"] = np.nan
d = d.sort_values(["sample", "mutation_key", "priority", "row_order"])
d = d.drop_duplicates(["sample", "mutation_key"])
d = d[d["VAF"].between(0, 1, inclusive="right") & d["mutation_key"].notna()].copy()
# The active original preparation does not impose an SNV-only gate.
# Cross-tissue sharing is evaluated within donor; infiltration is read verbatim.
group = d.groupby(["donor", "mutation_key"])
shared = group["tissue"].transform("nunique").ge(2)
d["infiltrating_solid"] = (d["tissue"].ne("Whole_Blood") &
    d["infiltration"].astype(str).str.upper().eq("TRUE"))
retain_blood = d.groupby(["donor", "mutation_key"])["infiltrating_solid"].transform("any")
d = d[~shared | (d["tissue"].eq("Whole_Blood") & retain_blood)].copy()
d.to_csv(f"{out}/selection_variants.tsv", sep="\t", index=False)
meta = d[["sample", "donor", "tissue", "age"]].drop_duplicates()
assert not meta["sample"].duplicated().any()
meta = meta.rename(columns={"age": "age_years"})
meta = meta.merge(pd.read_csv(depth_file, sep="\t")[["sample", "depth"]],
                  on="sample", how="left", validate="one_to_one")
assert meta["depth"].gt(100).all() and meta["age_years"].ge(0).all()
meta.to_csv(f"{out}/sample_metadata.tsv", sep="\t", index=False)
with open(f"{out}/samples.txt", "w") as handle:
    handle.write("".join(f"{sample}\n" for sample in sorted(meta["sample"])))
