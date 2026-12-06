"""Remove (read group, query name) pairs flagged on the original whole-genome alignment."""
import argparse
import csv
import json
import os
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path


NUCLEAR = {str(i) for i in range(1, 23)} | {"X", "Y"}
SUSPECT = "(flag.paired && !flag.munmap && mrefid != refid) || exists([SA])"


def is_nuclear(name):
    return name.removeprefix("chr") in NUCLEAR


def sam_lines(cmd):
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, encoding="ascii") as proc:
        for line in proc.stdout:
            yield line.rstrip("\r\n").split("\t")
        if proc.wait():
            raise subprocess.CalledProcessError(proc.returncode, cmd)


def tag(aln, prefix):
    return next((x[len(prefix):] for x in aln[11:] if x.startswith(prefix)), "")


def identity(aln):
    rg, name = tag(aln, "RG:Z:"), aln[0]
    if not rg or name == "*":
        raise ValueError(f"Cannot match suspect fragment reliably: RG={rg!r}, QNAME={name!r}")
    return rg, name


def discovery(tool, bam, label):
    # Only mapped primary/supplementary original chrM records can provide evidence.
    # There is deliberately no allele, site, BQ, MAPQ, duplicate or QC-fail cutoff here.
    signals = {}
    cmd = [tool, "view", "-F", "0x104", "-e", SUSPECT, bam, "chrM"]
    for aln in sam_lines(cmd):
        flag = int(aln[1])
        mate = bool(flag & 1 and not flag & 8 and is_nuclear(aln[6]))
        split = False
        for entry in tag(aln, "SA:Z:").rstrip(";").split(";"):
            if entry:
                fields = entry.split(",")
                if len(fields) != 6:
                    raise ValueError(f"Malformed SA tag on {aln[0]} in {bam}")
                split |= is_nuclear(fields[0])
        if mate or split:
            k = identity(aln)
            signals[k] = signals.get(k, 0) | int(mate) | (2 * int(split))
    counts = {k:sum(v == k for v in signals.values()) for k in (1, 2, 3)}
    return signals, dict(source=label, wgs=str(bam), mate=counts[1]+counts[3],
        split=counts[2]+counts[3], both=counts[3], either=len(signals))


def write_names(path, names):
    with path.open("w", encoding="ascii", newline="\n") as f:
        for n in names:
            f.write(n + "\n")


def clean_input(tool, label, bam, regions, source, flags, work, temp):
    dest = work / (label + ".bam")
    hdr = subprocess.check_output([tool, "view", "-H", bam], encoding="utf-8")
    sq, rgids = {}, set()
    for raw in hdr.splitlines():
        fields = raw.split("\t")
        if fields[0] in ("@SQ", "@RG"):
            tags = dict(x.split(":", 1) for x in fields[1:])
            if fields[0] == "@SQ":
                sq[tags["SN"]] = tags["LN"]
            else:
                rgids.add(tags["ID"])
    if sq.get("chrM") != "16569" or ((label == "wgs") != any(map(is_nuclear, sq))):
        raise ValueError(f"Unexpected reference dictionary in {bam}")
    if not {rg for rg, _ in flags} <= rgids:
        raise ValueError(f"Original flagged RG(s) absent from {bam} header; check BAM provenance")

    # First inspect only records matching a flagged QNAME. Usually a single inverse
    # QNAME filter suffices. Detect collisions before deciding which filter to use.
    names = temp / (label + ".names")
    seen, keep_names = set(), set()
    expected = 0
    if flags:
        write_names(names, {n for _, n in flags})
        for aln in sam_lines([tool, "view", "-N", names, bam, *regions]):
            k = identity(aln)
            if k in flags:
                seen.add(k)
                expected += 1
            else:
                keep_names.add(k[1])

    ordinary = {name for _, name in seen if name not in keep_names}
    collisions = defaultdict(set)
    for rg, name in seen:
        if name in keep_names:
            collisions[rg].add(name)
    filters = []
    if ordinary:
        write_names(names, ordinary)
        filters.append((["-N", "^" + str(names)], True))
    # When a name is reused in another RG, remove only the exact (RG,QNAME):
    # -U writes the complement of the conjunction (RG matches AND QNAME is listed).
    for i,(rg, qs) in enumerate(collisions.items()):
        path = temp / f"{label}.rg{i}.names"
        write_names(path, qs)
        filters.append((["-d", "RG:" + rg, "-N", path], False))
    if not filters:
        filters.append(([], True))

    current, region_args = bam, regions
    first = last = None
    for i,(settings, keep_matches) in enumerate(filters):
        out = dest if i == len(filters)-1 else temp / f"{label}.intermediate{i}.bam"
        ports = ["-o", out] if keep_matches else ["-o", os.devnull, "-U", out]
        stats = temp / "view.json"
        subprocess.run([tool,"view","--no-PG","-b","--save-counts",stats,*settings,*ports,
                        current,*region_args], check=True)
        counts = json.loads(stats.read_text())
        if first is None:
            first = counts["records_processed"]
        last = counts["records_filter_accepted" if keep_matches else "records_filter_rejected"]
        if current != bam:
            current.unlink()
        current, region_args = out, []
    if first - last != expected:
        raise ValueError(f"Expected to remove {expected} records from {bam}; observed {first-last}")
    subprocess.run([tool, "index", dest], check=True)
    return dict(source=label,input_bam=str(bam),discovery_wgs=str(source),
        records_before=first,records_removed=expected,records_after=last,
        flagged_fragments_in_input=len(seen),QNAMEs_requiring_RG_specific_removal=len({n for _,n in seen} & keep_names))


def table(path, records):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=records[0], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def main(a):
    a.out.mkdir(parents=True, exist_ok=True)
    if any(a.out.iterdir()):
        raise ValueError(f"Expected a new empty working directory: {a.out}")
    # A symlink may supply an external BAM index alongside the input BAM.
    m2w = a.wgs.absolute()
    msw = (a.mutserve_wgs or m2w).absolute()
    out = a.out
    with tempfile.TemporaryDirectory(dir=out) as tmpdir:
        tmp = Path(tmpdir)
        mflags, source = discovery(a.samtools, m2w, "mutect2_wgs")
        sources = [source]
        if m2w.samefile(msw):
            sflags = mflags
        else:
            sflags, other = discovery(a.samtools, msw, "mutserve_wgs")
            sources.append(other)
        records = [clean_input(a.samtools, "wgs", msw, ["chrM"], msw, sflags, out, tmp)]
        for label, bam in (("standard", a.standard), ("shifted", a.shifted)):
            records.append(clean_input(a.samtools, label, bam, [], m2w, mflags, out, tmp))
        table(out/"discovery.tsv", sources)
        table(out/"counts.tsv", records)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--wgs", type=Path, required=True, help="original WGS used by Mutect2")
    p.add_argument("--mutserve-wgs", type=Path, help="if different, original WGS used by Mutserve")
    p.add_argument("--standard", type=Path, required=True, help="standard mitochondrial alignment")
    p.add_argument("--shifted", type=Path, required=True, help="shifted mitochondrial alignment")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--samtools", default=os.environ.get("SAMTOOLS", "samtools"))
    main(p.parse_args())
