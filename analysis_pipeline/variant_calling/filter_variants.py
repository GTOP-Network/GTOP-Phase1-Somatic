#!/usr/bin/env python3
from collections import defaultdict
from bisect import bisect_left


def key(record):
    return record.contig, record.pos, record.ref.upper(), record.alts[0].upper()


def load_bed(path):
    intervals = defaultdict(list)
    with open(path) as handle:
        for line in handle:
            if line.strip() and not line.startswith("#"):
                chrom, start, end = line.rstrip().split("\t")[:3]
                intervals[chrom].append((int(start), int(end)))
    merged = {}
    for chrom, rows in intervals.items():
        merged[chrom] = []
        for start, end in sorted(rows):
            if merged[chrom] and start <= merged[chrom][-1][1]:
                previous = merged[chrom][-1]
                merged[chrom][-1] = previous[0], max(previous[1], end)
            else:
                merged[chrom].append((start, end))
    return merged


def overlaps(intervals, record):
    rows = intervals.get(record.contig, [])
    starts = [start for start, _ in rows]
    i = bisect_left(starts, record.stop) - 1
    return i >= 0 and rows[i][1] > record.start


def alt_reads(record, bam):
    pos = record.start
    ref, alt = record.ref.upper(), record.alts[0].upper()
    for column in bam.pileup(record.contig, max(0, pos - 1), pos + len(ref) + 1,
                             truncate=True, min_base_quality=0,
                             max_depth=1000000, stepper="samtools"):
        if column.reference_pos != pos:
            continue
        for pileup in column.pileups:
            read = pileup.alignment
            qpos = pileup.query_position
            if qpos is None:
                continue
            seq = read.query_sequence.upper()
            if len(ref) == len(alt) == 1:
                supports_alt = seq[qpos] == alt
            elif len(alt) > len(ref):
                ins = alt[len(ref):]
                supports_alt = pileup.indel == len(ins) and seq[qpos + 1:qpos + 1 + len(ins)] == ins
            elif len(ref) > len(alt):
                supports_alt = pileup.indel == -(len(ref) - len(alt))
            else:
                supports_alt = False
            if supports_alt:
                bq = read.query_qualities[qpos] if read.query_qualities else 0
                yield read, bq


def clustered(records, window=1000):
    ordered = sorted(records, key=lambda r: (r.contig, r.start))
    removed = set()
    left = 0
    for right, record in enumerate(ordered):
        while left < right and (ordered[left].contig != record.contig or
                                record.start - ordered[left].start > window):
            left += 1
        if right - left >= 1:
            removed.update(id(r) for r in ordered[left:right + 1])
    return [r for r in records if id(r) not in removed]


def homopolymer(record, fasta):
    start = max(0, record.start - 30)
    seq = fasta.fetch(record.contig, start, record.stop + 30).upper()
    left = record.start - start
    right = record.stop - start
    i = 0
    while i < len(seq):
        j = i + 1
        while j < len(seq) and seq[j] == seq[i]:
            j += 1
        if j - i > 3 and i < right and j > left:
            return True
        i = j
    return False


def consensus_candidates(single_callers, paired_callers, mosaicforecast_pass):
    single = defaultdict(set)
    paired = defaultdict(set)
    representative = {}
    for index, records in enumerate(single_callers):
        for record in records:
            single[key(record)].add(index)
            representative.setdefault(key(record), record)
    for index, records in enumerate(paired_callers):
        for record in records:
            paired[key(record)].add(index)
            representative.setdefault(key(record), record)
    accepted = {variant for variant, callers in single.items()
                if len(callers) >= 2 and variant in mosaicforecast_pass}
    accepted.update(variant for variant, callers in paired.items() if len(callers) >= 2)
    return [record for variant, record in representative.items() if variant in accepted]


def is_chromosomal(record, chromosomes):
    return record.contig in chromosomes and record.contig.lower() not in {
        "m", "mt", "chrm", "chrmt"
    }


def filter_variants(records, bam, fasta, chromosomes, ref_alt_failures, gnomad_af,
                    vaf_by_key, depth_by_key,
                    mean_depth, sd_depth, segdup, telomere_centromere,
                    repeatmasker, misassembled):
    records = [r for r in records if is_chromosomal(r, chromosomes)]
    records = [r for r in records if key(r) not in ref_alt_failures]
    records = [r for r in records if gnomad_af.get(key(r), 0) <= 0.0001]
    records = [r for r in records if vaf_by_key[key(r)] <= 0.35]
    records = clustered(records)
    records = [r for r in records if not overlaps(segdup, r)]
    records = [r for r in records if not overlaps(telomere_centromere, r)]

    kept = []
    for record in records:
        reads = list(alt_reads(record, bam))
        depth = depth_by_key[key(record)]
        if len(reads) <= 2:
            continue
        if not any(not read.is_reverse for read, _ in reads) or not any(read.is_reverse for read, _ in reads):
            continue
        if not (mean_depth - 3 * sd_depth <= depth <= mean_depth + 3 * sd_depth):
            continue
        if sum(any(op in (4, 5) for op, _ in (read.cigartuples or ()))
               for read, _ in reads) / len(reads) > 0.5:
            continue
        if abs(len(record.ref) - len(record.alts[0])) > 20:
            continue
        is_indel = len(record.ref) != len(record.alts[0])
        if is_indel:
            if overlaps(repeatmasker, record):
                continue
            if homopolymer(record, fasta):
                continue
        mean_bq = sum(bq for _, bq in reads) / len(reads)
        mean_mq = sum(read.mapping_quality for read, _ in reads) / len(reads)
        if mean_bq < 25 or mean_mq < 25:
            continue
        if overlaps(misassembled, record):
            continue
        kept.append(record)
    return kept


def remove_recurrent(cohort):
    donors_by_variant = defaultdict(set)
    for donor, records in cohort.items():
        for hg38_key, _record in records:
            if hg38_key is not None:
                donors_by_variant[hg38_key].add(donor)
    recurrent = {variant for variant, donors in donors_by_variant.items() if len(donors) >= 2}
    filtered = {
        donor: [record for hg38_key, record in records
                if hg38_key is None or hg38_key not in recurrent]
        for donor, records in cohort.items()
    }
    return filtered
