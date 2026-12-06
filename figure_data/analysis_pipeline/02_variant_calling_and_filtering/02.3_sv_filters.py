#!/usr/bin/env python3
"""SV caller provenance and Kanpig support filtering used before Truvari collapse."""
from __future__ import annotations
import argparse
import re
import pysam

# ---- 1. Annotate original callers and restore supporting callers after collapse ----
def callers(value) -> set[str]:
    if value is None:
        return set()
    values = value if isinstance(value, tuple) else (value,)
    result: set[str] = set()
    for item in values:
        result.update(x for x in re.split(r"[,|]", str(item)) if x and x != ".")
    return result

def ensure_header(header) -> None:
    if "CALLERS" not in header.info:
        header.info.add(
            "CALLERS", ".", "String", "SV callers supporting this representation"
        )
    if "CALLER_COUNT" not in header.info:
        header.info.add(
            "CALLER_COUNT", 1, "Integer", "Number of distinct supporting SV callers"
        )
    if "CALLER_RECORD_ID" not in header.info:
        header.info.add(
            "CALLER_RECORD_ID", 1, "String", "Stable ID assigned before SV collapsing"
        )
    if "ORIGINAL_ID" not in header.info:
        header.info.add("ORIGINAL_ID", 1, "String", "VCF ID before caller annotation")

def annotate(args) -> None:
    source = pysam.VariantFile(args.input)
    header = source.header.copy()
    ensure_header(header)
    output = pysam.VariantFile(args.output, "wz", header=header)
    count = 0
    for count, record in enumerate(source, start=1):
        original_id = record.id
        stable_id = f"{args.caller}_{args.sample}_{count}"
        record.translate(header)
        if original_id not in (None, "."):
            record.info["ORIGINAL_ID"] = original_id
        record.id = stable_id
        record.info["CALLER_RECORD_ID"] = stable_id
        record.info["CALLERS"] = (args.caller,)
        record.info["CALLER_COUNT"] = 1
        output.write(record)
    output.close()
    source.close()
    print(f"Annotated {count} {args.caller} records for {args.sample}")

def collapse_target(record) -> str | None:
    for name in ("CollapseId", "COLLAPSEID", "MatchId", "MATCHID"):
        if name in record.header.info:
            value = record.info.get(name)
            if value not in (None, "."):
                if isinstance(value, tuple):
                    value = value[0]
                return str(value)
    return None

def consolidate(args) -> None:
    kept = pysam.VariantFile(args.kept)
    removed = pysam.VariantFile(args.removed)
    header = kept.header.copy()
    ensure_header(header)

    records = []
    id_to_index: dict[str, int] = {}
    support: list[set[str]] = []
    for record in kept:
        record.translate(header)
        records.append(record)
        support.append(callers(record.info.get("CALLERS")))
        # Truvari versions use CollapseId either as a shared cluster identifier
        # or as a pointer to the retained record ID. Index both conventions.
        for identifier in (
            record.id,
            record.info.get("CALLER_RECORD_ID"),
            collapse_target(record),
        ):
            if identifier not in (None, "."):
                id_to_index[str(identifier)] = len(records) - 1

    collapsed = 0
    unresolved = []
    for record in removed:
        target = collapse_target(record)
        if target is None or target not in id_to_index:
            unresolved.append(f"{record.contig}:{record.pos}:{record.id or '.'}")
            continue
        support[id_to_index[target]].update(callers(record.info.get("CALLERS")))
        collapsed += 1

    if unresolved:
        preview = ", ".join(unresolved[:5])
        raise SystemExit(
            "Cannot associate collapsed records with their representative. "
            "Expected Truvari CollapseId/MatchId pointing to the retained record ID. "
            f"Unresolved {len(unresolved)} record(s), for example: {preview}"
        )

    output = pysam.VariantFile(args.output, "w", header=header)
    for record, names in zip(records, support):
        ordered = tuple(sorted(names))
        record.info["CALLERS"] = ordered
        record.info["CALLER_COUNT"] = len(ordered)
        output.write(record)
    output.close()
    kept.close()
    removed.close()
    print(f"Consolidated caller support from {collapsed} collapsed records")

# ---- 2. Keep total ALT support >=2 and use it as QUAL for maxqual collapse ----
def allele_depth(sample) -> tuple[int, int]:
    ad = sample.get("AD")
    if ad is None:
        return 0, 0
    if len(ad) > 2:
        raise ValueError(
            f"Expected biallelic FORMAT/AD with two values, observed {ad!r}. "
            "Run bcftools merge with '-m none' before this step."
        )
    # Missing AD is commonly decoded by pysam as (), (None,), or (None, None).
    # Pad absent ref/alt entries with zero; a single numeric value represents
    # reference depth with missing alternate depth.
    ref = 0 if len(ad) < 1 or ad[0] is None else int(ad[0])
    alt = 0 if len(ad) < 2 or ad[1] is None else int(ad[1])
    if ref < 0 or alt < 0:
        raise ValueError(f"Negative FORMAT/AD value observed: {ad!r}")
    return ref, alt

def filter_support(args: argparse.Namespace) -> None:
    source = pysam.VariantFile(args.input)
    header = source.header.copy()
    if "TOTAL_ALT_SUPPORT" not in header.info:
        header.info.add(
            "TOTAL_ALT_SUPPORT",
            1,
            "Integer",
            "Sum of kanpig alternate-allele read support across all samples",
        )
    if "PRE_COLLAPSE_QUAL" not in header.info:
        header.info.add(
            "PRE_COLLAPSE_QUAL",
            1,
            "Float",
            "QUAL before replacement by TOTAL_ALT_SUPPORT for Truvari maxqual",
        )

    output = pysam.VariantFile(args.output, "wz", header=header)
    kept = 0
    discarded = 0
    for record in source:
        if len(record.alleles or ()) != 2:
            raise ValueError(
                f"Non-biallelic record at {record.contig}:{record.pos}; "
                "the merged VCF must be produced with bcftools '-m none'"
            )
        alt_support = sum(
            allele_depth(record.samples[sample])[1]
            for sample in source.header.samples
        )
        if alt_support < args.min_alt_support:
            discarded += 1
            continue
        # Records yielded by ``source`` remain bound to the input header.  The
        # fields above were added to the copied output header, so translate the
        # record before assigning them; otherwise pysam raises ``unknown INFO``.
        record.translate(header)
        record.info["TOTAL_ALT_SUPPORT"] = alt_support
        # Truvari --keep maxqual selects the record with the highest QUAL.
        if record.qual is not None:
            record.info["PRE_COLLAPSE_QUAL"] = float(record.qual)
        record.qual = float(alt_support)
        output.write(record)
        kept += 1

    output.close()
    source.close()
    print(f"Kept {kept} variants; discarded {discarded} variants")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['annotate', 'consolidate', 'filter-support'])
    parser.add_argument('--input')
    parser.add_argument('--output', required=True)
    parser.add_argument('--caller', choices=['delly', 'sniffles', 'severus'])
    parser.add_argument('--sample')
    parser.add_argument('--kept')
    parser.add_argument('--removed')
    parser.add_argument('--min-alt-support', type=int, default=2)
    args = parser.parse_args()
    if args.action == 'filter-support':
        filter_support(args)
    else:
        globals()[args.action](args)

if __name__ == '__main__':
    main()
