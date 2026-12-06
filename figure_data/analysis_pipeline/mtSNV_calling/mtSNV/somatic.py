"""Assign tissue sharing from full dual-PASS calls, then select putative somatic SNVs."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd


ALLELE = ["CHROM", "POS", "REF", "ALT"]
DONOR_ALLELE = ["donor", *ALLELE]
SAMPLE_ALLELE = ["sample", *ALLELE]
# Standard chrM coordinates, 1-based and inclusive.
DNA_BLACKLIST = (
    (66, 71), (300, 316), (513, 526), (566, 573),
    (3106, 3107), (12418, 12425), (16181, 16194),
)


def load_inputs(manifest, run_dir):
    columns = ["sample", "donor", "tissue", "haplocheck_qc"]
    samples = pd.read_csv(manifest, sep="\t", usecols=columns, dtype=str, keep_default_na=False)
    if samples.empty or samples.eq("").any().any() or samples["sample"].duplicated().any():
        raise ValueError("Provide one complete manifest row per sample.")
    if not samples["sample"].str.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*").all():
        raise ValueError("Use filename-safe sample identifiers.")
    if not samples.haplocheck_qc.isin(["PASS", "FAIL", "UNKNOWN"]).all():
        raise ValueError("haplocheck_qc must be PASS, FAIL or UNKNOWN.")
    tables = []
    for sample in samples["sample"]:
        path = run_dir / "evidence" / f"{sample}.tsv.gz"
        table = pd.read_csv(path, sep="\t", keep_default_na=False,
                            dtype={"sample": str}, float_precision="round_trip")
        if not table["sample"].eq(sample).all() or table.duplicated(SAMPLE_ALLELE).any():
            raise ValueError(f"Inconsistent sample or repeated sample–allele key in {path}")
        # A header-only table records a completed sample with no consensus calls.
        if not table.empty:
            tables.append(table)
    full = pd.concat(tables, ignore_index=True) if tables else table
    return samples, full.merge(samples, on="sample", validate="many_to_one")


def classify(full, available):
    origin = (full.groupby(DONOR_ALLELE).tissue.nunique()
              .rename("full_pass_tissues").reset_index())
    origin["sampled_tissues"] = origin.donor.map(available)
    origin["origin"] = "putative_somatic"
    origin.loc[origin.full_pass_tissues.eq(origin.sampled_tissues), "origin"] = "all_tissues_shared"
    origin.loc[origin.sampled_tissues.lt(2), "origin"] = "undetermined"
    return origin


def select_somatic(full, origin, numt_sites):
    somatic = origin.loc[origin.origin.eq("putative_somatic")]
    calls = full.merge(somatic, on=DONOR_ALLELE, validate="many_to_one")
    keep = calls.MPOS_lt4.eq("PASS") & calls.Strand_Aging_code.eq("PASS")
    for caller in ("Mutect2", "Mutserve"):
        keep &= calls[f"{caller}_AF"].between(0.005, 0.95, inclusive="neither")
        keep &= calls[f"{caller}_ALT_AD"].ge(3)

    for start, end in DNA_BLACKLIST:
        keep &= ~(calls.CHROM.eq("chrM") & calls.POS.between(start, end))
    numt = pd.read_csv(numt_sites, sep="\t")
    keep &= ~calls.POS.isin(numt.loc[numt.CHROM.eq("chrM"), "POS"])

    final = calls.loc[keep].sort_values(SAMPLE_ALLELE).copy()
    final["retained_tissues"] = final.groupby(DONOR_ALLELE).tissue.transform("nunique")
    return final


def main(manifest, run_dir, numt_sites):
    dest = run_dir / "cohort"
    if dest.exists():
        raise FileExistsError(f"Output already exists: {dest}. Use a fresh run directory.")
    samples, full = load_inputs(manifest, run_dir)
    # Keep QC-passing zero-call tissues in the denominator for tissue sharing.
    samples = samples.loc[samples.haplocheck_qc.eq("PASS")]
    full = full.loc[full["sample"].isin(samples["sample"])]
    available = samples.groupby("donor").tissue.nunique()
    origin = classify(full, available)
    final = select_somatic(full, origin, numt_sites)
    eligible = samples.loc[samples.donor.map(available).ge(2),
                           ["sample", "donor", "tissue"]].copy()
    eligible["SNVs"] = eligible["sample"].map(final.groupby("sample").size()).fillna(0).astype(int)
    with TemporaryDirectory(dir=run_dir) as tmp:
        stage = Path(tmp) / "cohort"
        stage.mkdir()
        for frame, name in [(final, "somatic.final.tsv.gz"), (origin, "donor_origin.tsv.gz"),
                            (eligible, "sample_counts.tsv")]:
            frame.to_csv(stage / name, sep="\t", index=False, na_rep="NA")
        stage.rename(dest)
    print(f"{len(final)} sample–SNV records, {len(final[ALLELE].drop_duplicates())} distinct SNVs; "
          f"{len(eligible)} eligible samples.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=Path, required=True, help="Sample manifest (TSV)")
    parser.add_argument("--run-dir", type=Path, required=True, help="Run directory containing evidence/")
    parser.add_argument("--numt-sites", type=Path, required=True, help="Downloaded mitoclock NUMT_FP.txt")
    args = parser.parse_args()
    main(args.samples, args.run_dir, args.numt_sites)
