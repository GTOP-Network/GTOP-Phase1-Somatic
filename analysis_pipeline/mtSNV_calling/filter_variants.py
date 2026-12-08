"""Somatic mtDNA SNV selection from normalized, allele-specific calls."""

SNV = ["CHROM", "POS", "REF", "ALT"]
BLACKLIST = [(66, 71), (300, 316), (513, 526), (566, 573),
             (3106, 3107), (12418, 12425), (16181, 16194)]


def mutserve_support(raw, alt):
    """Recover alternate depth and VAF from one Mutserve raw record."""
    forward = round(raw["%" + alt] * raw["COV-FWD"])
    reverse = round(raw["%" + alt.lower()] * raw["COV-REV"])
    depth = forward + reverse
    return depth, depth / raw["COV-TOTAL"]


def consensus_candidates(mutect2, mutserve):
    m2 = mutect2.loc[(mutect2.FILTER == "PASS") & mutect2.AS_FilterStatus.isin(["SITE", "PASS"])]
    ms = mutserve.loc[(mutserve.Filter == "PASS") & mutserve.Type.isin([1, 2])]
    calls = m2.merge(ms, on=["sample", *SNV], validate="one_to_one")
    positive = (calls.Mutect2_AF > 0) & (calls.Mutserve_AF > 0)
    supported = (calls.Mutect2_ALT_AD > 0) & (calls.Mutserve_ALT_AD > 0)
    return calls.loc[positive & supported]


def somatic_candidates(calls, samples):
    # Count all QC-passing tissues, including tissues with no consensus calls.
    passed = samples.loc[samples.haplocheck_qc == "PASS"]
    total = passed.groupby("donor").tissue.nunique()
    eligible = passed.loc[passed.donor.map(total) >= 2, ["sample", "donor", "tissue"]]

    # Assess sharing before the final VAF and depth thresholds.
    calls = calls.merge(eligible, on="sample", validate="many_to_one")
    detected = calls.groupby(["donor", *SNV]).tissue.transform("nunique")
    return calls.loc[detected < calls.donor.map(total)]


def filter_variants(calls, numt_sites):
    keep = (calls.MPOS >= 4) & calls.strand_pass.eq(True)
    for caller in ["Mutect2", "Mutserve"]:
        keep &= calls[f"{caller}_AF"].between(0.005, 0.95, inclusive="neither")
        keep &= calls[f"{caller}_ALT_AD"] >= 3

    for start, end in BLACKLIST:
        keep &= ~calls.POS.between(start, end)
    keep &= ~calls.POS.isin(numt_sites.loc[numt_sites.CHROM == "chrM", "POS"])
    return calls.loc[keep].copy()
