"""Remove fragments linking mitochondrial and nuclear sequences."""
import pysam

NUCLEAR = {str(i) for i in range(1, 23)} | {"X", "Y"}


def nuclear(contig):
    return contig.removeprefix("chr") in NUCLEAR


def flagged_fragments(wgs):
    flagged = set()
    with pysam.AlignmentFile(wgs) as bam:
        for read in bam.fetch("chrM"):
            if read.is_unmapped or read.is_secondary:
                continue
            mate = read.is_paired and not read.mate_is_unmapped and nuclear(read.next_reference_name)
            sa = read.get_tag("SA").rstrip(";").split(";") if read.has_tag("SA") else []
            split = any(nuclear(segment.split(",")[0]) for segment in sa)
            if mate or split:
                flagged.add((read.get_tag("RG"), read.query_name))
    return flagged


def filter_bam(source, output, flagged, wgs=False):
    with pysam.AlignmentFile(source) as bam, pysam.AlignmentFile(output, "wb", template=bam) as out:
        reads = bam.fetch("chrM") if wgs else bam.fetch(until_eof=True)
        for read in reads:
            if (read.get_tag("RG"), read.query_name) not in flagged:
                out.write(read)
    pysam.index(output)


if __name__ == "__main__":
    # Supply the original WGS and the two realigned BAMs for the same sample.
    wgs = "/path/to/sample.bam"
    flagged = flagged_fragments(wgs)
    filter_bam(wgs, "mutserve.bam", flagged, wgs=True)
    filter_bam("standard/mt.bam", "standard.bam", flagged)
    filter_bam("shifted/mt.bam", "shifted.bam", flagged)
