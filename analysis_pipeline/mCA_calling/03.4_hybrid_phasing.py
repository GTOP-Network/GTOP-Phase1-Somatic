#!/usr/bin/env python3
"""Read-backed phase constraints refine statistical SNP anchors and extend to observed indels."""
import argparse, bisect, collections, contextlib, csv, dataclasses, gzip, itertools, math, re, subprocess, sys
from pathlib import Path
VERSION = "1.0.0"


@contextlib.contextmanager
def text_input(path):
    if str(path).endswith(".bcf"):
        p = subprocess.Popen(["bcftools", "view", "-Ov", str(path)], stdout=subprocess.PIPE, text=True)
        try:
            yield p.stdout
        finally:
            p.stdout.close()
            code = p.wait()
            if code:
                raise RuntimeError(f"bcftools exited {code}: {path}")
    else:
        opener = gzip.open if str(path).endswith((".gz", ".bgz")) else open
        with opener(path, "rt") as f:
            yield f

@dataclasses.dataclass
class Record:
    fields: list
    fmt: dict

    @property
    def key(self):
        return self.fields[0], int(self.fields[1]), self.fields[3], self.fields[4]

    @property
    def pos(self):
        return int(self.fields[1])

    @property
    def gt(self):
        return self.fmt.get("GT", ".")

    @property
    def alleles(self):
        try:
            return tuple(None if x == "." else int(x) for x in re.split(r"[/|]", self.gt))
        except ValueError:
            raise ValueError(f"Invalid GT {self.gt} at {self.key}") from None

    @property
    def het(self):
        return len(self.alleles) == 2 and sorted(x for x in self.alleles if x is not None) == [0, 1]

    @property
    def orientation(self):
        return self.alleles[0] if self.het and "|" in self.gt else None

    @property
    def ps(self):
        value = self.fmt.get("PS", ".")
        if value == ".":
            return None
        if not value.isdigit():
            raise ValueError(f"PS must be an integer at {self.key}: {value}")
        return value

    @property
    def snp(self):
        return self.fields[3] in "ACGT" and self.fields[4] in "ACGT" and len(self.fields[3]) == len(self.fields[4]) == 1

    def copy(self):
        return Record(self.fields.copy(), self.fmt.copy())

    def unphase(self):
        self.fmt["GT"] = "/".join("." if x is None else str(x) for x in self.alleles)
        for key in ("PS", "HP", "PQ", "PID", "PGT"):
            self.fmt.pop(key, None)

    def phase(self, orientation, ps=None):
        assert self.het
        self.fmt["GT"] = f"{orientation}|{1-orientation}"
        self.fmt["PS"] = ps if ps is not None else "."

    def flag(self, name):
        info = [] if self.fields[7] == "." else self.fields[7].split(";")
        if name not in info:
            info.append(name)
        self.fields[7] = ";".join(info)

class VCF:
    def __init__(self, path, sample=None, chromosome=None):
        self.path, self.meta, self.records = str(path), [], {}
        requested_chromosome = chromosome
        with text_input(path) as f:
            for line in f:
                if line.startswith("##"):
                    self.meta.append(line.rstrip())
                    continue
                if line.startswith("#CHROM"):
                    names = line.rstrip().split("\t")[9:]
                    if sample is None:
                        if len(names) != 1:
                            raise ValueError(f"Expected single-sample VCF: {path}")
                        sample = names[0]
                    if sample not in names:
                        raise ValueError(f"Sample {sample!r} absent from {path}")
                    index = names.index(sample) + 9
                    self.sample = sample
                    break
            else:
                raise ValueError(f"No #CHROM header: {path}")
            previous_pos = -1
            for line in f:
                if line.startswith("#"):
                    continue
                a = line.rstrip("\n").split("\t")
                if requested_chromosome is not None and a[0] != requested_chromosome:
                    continue
                if len(a) <= index:
                    raise ValueError(f"Truncated VCF record: {path}")
                if chromosome is None:
                    chromosome = a[0]
                if a[0] != chromosome:
                    raise ValueError("Process one chromosome per invocation")
                if int(a[1]) < previous_pos:
                    raise ValueError(f"Unsorted VCF: {path}")
                previous_pos = int(a[1])
                r = Record(a[:8], dict(zip(a[8].split(":"), a[index].split(":"))))
                if r.key in self.records:
                    raise ValueError(f"Duplicate normalized allele: {r.key}")
                self.records[r.key] = r

def write_vcf(path, template, records, sample=None):
    additions = {
        ("FORMAT", "GT"): '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        ("FORMAT", "PS"): '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Original read-backed phase set; scaffold provides global orientation">',
        ("FORMAT", "HPSRC"): '##FORMAT=<ID=HPSRC,Number=1,Type=String,Description="Hybrid phase evidence or reason phase was removed">',
        ("INFO", "PHASE_SCAFFOLD"): '##INFO=<ID=PHASE_SCAFFOLD,Number=0,Type=Flag,Description="Genotype-concordant statistical scaffold anchor">',
    }
    with open(path, "w") as f:
        for line in template.meta:
            m = re.match(r"##(FORMAT|INFO)=<ID=([^,>]+)", line)
            if m and tuple(m.groups()) in additions:
                continue
            f.write(line + "\n")
        for line in additions.values():
            f.write(line + "\n")
        f.write(f"##hybrid_phase_version={VERSION}\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + (sample or template.sample) + "\n")
        for r in sorted(records, key=lambda x: (x.pos, x.fields[3], x.fields[4])):
            fmt = ["GT"] + [k for k in r.fmt if k != "GT"]
            f.write("\t".join(r.fields + [":".join(fmt), ":".join(str(r.fmt.get(k, ".")) for k in fmt)]) + "\n")

def biallelic(r):
    return "," not in r.fields[4] and r.fields[4] != "." and not any(c in r.fields[4] for c in "<*>[]")


def scaffold(args):
    observed = VCF(args.observed)
    stat = VCF(args.statistical)
    if observed.sample != stat.sample:
        raise ValueError("Observed and statistical sample names differ")
    counts, out = collections.Counter(), []
    for key, r0 in observed.records.items():
        counts["observed"] += 1
        # Beagle may process SNPs and indels; hybrid correction uses SNP anchors.
        # Indels are subsequently connected through the existing WhatsHap blocks.
        if not r0.snp:
            counts["non_snp_not_scaffold_anchor"] += 1
            continue
        other = stat.records.get(key)
        if other is None:
            counts["absent_from_statistical"] += 1
            continue
        if not r0.het:
            counts["observed_not_heterozygous"] += 1
            continue
        if sorted(x for x in other.alleles if x is not None) != [0, 1]:
            counts["genotype_discordant"] += 1
            continue
        if other.orientation is None:
            counts["statistical_not_phased"] += 1
            continue
        r = r0.copy()
        r.unphase()
        r.phase(other.orientation)
        r.flag("PHASE_SCAFFOLD")
        r.fmt["HPSRC"] = "STAT"
        out.append(r)
    if not out:
        raise ValueError("No concordant phased scaffold heterozygotes")
    counts["scaffold_anchors"] = len(out)
    write_vcf(args.output, observed, out)

class ParityDSU:
    """xor parity constraints, independent of allele names and block orientation."""
    def __init__(self, n):
        self.parent = list(range(n))
        self.parity = [0] * n
        self.size = [1] * n

    def find(self, x):
        if self.parent[x] != x:
            p = self.parent[x]
            root, val = self.find(p)
            self.parity[x] ^= val
            self.parent[x] = root
        return self.parent[x], self.parity[x]

    def join(self, a, b, relation):
        ra, xa = self.find(a)
        rb, xb = self.find(b)
        if ra == rb:
            return (xa ^ xb) == relation
        if self.size[ra] < self.size[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        self.parity[rb] = xa ^ xb ^ relation
        self.size[ra] += self.size[rb]
        return True

def refine(args):
    base, reads = VCF(args.scaffold), VCF(args.reads)
    if base.sample != reads.sample:
        raise ValueError("Scaffold and read-backed sample names differ")
    keys = sorted(base.records, key=lambda k: (k[1], k[2], k[3]))
    dsu = ParityDSU(len(keys))
    counts, ps_last = collections.Counter(), {}
    # Give all within-PS edges priority, including interleaved phase sets.
    for i, key in enumerate(keys):
        r, read = base.records[key], reads.records.get(key)
        if r.orientation is None:
            raise ValueError(f"Nonphased scaffold anchor: {key}")
        if read is None or read.orientation is None or read.ps is None:
            continue
        if sorted(read.alleles) != sorted(r.alleles):
            counts["read_genotype_discordant"] += 1
            continue
        if read.ps in ps_last:
            prev_i, prev_read = ps_last[read.ps]
            if not dsu.join(prev_i, i, prev_read.orientation ^ read.orientation):
                raise ValueError("Inconsistent read-backed parity constraints")
            counts["read_backed_edges"] += 1
        ps_last[read.ps] = (i, read)
    rejected = []
    for i in range(1, len(keys)):
        a, b = base.records[keys[i-1]], base.records[keys[i]]
        if not dsu.join(i-1, i, a.orientation ^ b.orientation):
            rejected.append((a, b))
    # Each chromosome is globally connected by scaffold edges; its absolute label
    # is arbitrary, so retain the first scaffold anchor's label.
    root_value = {}
    out = []
    for i, key in enumerate(keys):
        original = base.records[key]
        root, x = dsu.find(i)
        root_value.setdefault(root, original.orientation ^ x)
        orientation = root_value[root] ^ x
        r = original.copy()
        read = reads.records.get(key)
        ps = read.ps if read and read.orientation is not None else None
        r.unphase()
        r.phase(orientation, ps)
        r.fmt["HPSRC"] = "REFINED_SCAFFOLD"
        counts["flipped_anchors"] += orientation != original.orientation
        out.append(r)
    counts["overridden_statistical_edges"] = len(rejected)
    counts["anchors"] = len(out)
    counts["global_components"] = len(root_value)
    write_vcf(args.output, base, out)

def extend(args):
    observed, scaffold_v, reads = VCF(args.observed), VCF(args.scaffold), VCF(args.reads)
    if len({observed.sample, scaffold_v.sample, reads.sample}) != 1:
        raise ValueError("Observed, scaffold and read-backed sample names differ")
    blocks = collections.defaultdict(list)
    counts = collections.Counter()
    for key, read in reads.records.items():
        obs = observed.records.get(key)
        if obs and obs.het and read.orientation is not None and read.ps is not None and sorted(obs.alleles) == sorted(read.alleles):
            blocks[read.ps].append((key, read))
    anchors_by_ps, masks = {}, []
    for ps, members in blocks.items():
        anchors = []
        for key, read in members:
            anchor = scaffold_v.records.get(key)
            if anchor and anchor.orientation is not None:
                anchors.append((read.pos, anchor.orientation ^ read.orientation))
        anchors.sort()
        anchors_by_ps[ps] = ([p for p, _ in anchors], [flip for _, flip in anchors])
        for (left, a), (right, b) in zip(anchors, anchors[1:]):
            if a != b:
                masks.append((members[0][0][0], left, right, ps))
    out = []
    with open("/dev/null", "w") as audit:
        audit.write("chrom\tpos\tref\talt\tinput_GT\toutput_GT\tPS\tstatus\n")
        for key, original in observed.records.items():
            r, read, anchor = original.copy(), reads.records.get(key), scaffold_v.records.get(key)
            r.unphase()
            status = "NOT_HETEROZYGOUS"
            if anchor is not None:
                if not original.het or anchor.orientation is None:
                    raise ValueError(f"Invalid scaffold anchor: {key}")
                r.phase(anchor.orientation, read.ps if read and read.orientation is not None else anchor.ps)
                r.flag("PHASE_SCAFFOLD")
                status = "REFINED_SCAFFOLD"
            elif original.het:
                status = "NO_READ_PHASE"
                if read and sorted(x for x in read.alleles if x is not None) != [0, 1]:
                    status = "READ_GENOTYPE_DISCORDANT"
                elif read and read.orientation is not None and read.ps is not None:
                    positions, flips = anchors_by_ps.get(read.ps, ([], []))
                    if not positions:
                        status = "UNANCHORED_READ_BLOCK"
                    else:
                        j = bisect.bisect_right(positions, r.pos)
                        if j and j < len(positions) and flips[j-1] != flips[j]:
                            status = "MASKED_SWITCH_INTERVAL"
                        else:
                            flip = flips[j-1] if j else flips[0]
                            r.phase(read.orientation ^ flip, read.ps)
                            status = "READ_ANCHORED"
            r.fmt["HPSRC"] = status
            # Never change the observed genotype, including partial missing calls.
            assert sorted(r.alleles, key=lambda x: -1 if x is None else x) == sorted(original.alleles, key=lambda x: -1 if x is None else x)
            counts[status] += 1
            counts["phased_heterozygotes"] += r.orientation is not None
            audit.write("\t".join(map(str, [key[0], key[1], key[2], key[3], original.gt, r.gt, r.ps or ".", status])) + "\n")
            out.append(r)
    counts["read_scaffold_conflict_intervals"] = len(masks)
    if not counts["phased_heterozygotes"]:
        raise ValueError("Final output has no globally anchored heterozygotes")
    write_vcf(args.output, observed, out)

def clean_variant_vcf(source, output, rename=None, audit=None):
    """Keep explicit small variants; retain one best record per normalized allele.

    Duplicate key: CHROM/POS/REF/ALT. Prefer complete GTs, then mean GQ,
    Beagle DR2 and mean DP; exact ties keep the first record. All sample fields
    come from the selected record without mixing genotype/phase from others.
    """
    import itertools
    counts = collections.Counter()
    def number(value):
        try:
            x = float(value)
            return x if math.isfinite(x) else -1.0
        except (TypeError, ValueError):
            return -1.0
    def score(fields):
        fmt = fields[8].split(":")
        cells = [dict(zip(fmt, value.split(":"))) for value in fields[9:]]
        complete = sum(bool(re.fullmatch(r"[01][/|][01]|[01]", c.get("GT", "."))) for c in cells)
        q = [number(c.get("GQ")) for c in cells]
        dp = [number(c.get("DP")) for c in cells]
        info = dict(item.split("=", 1) for item in fields[7].split(";") if "=" in item)
        return complete, sum(q)/max(1,len(q)), number(info.get("DR2")), sum(dp)/max(1,len(dp))
    def allowed(f):
        if not re.fullmatch(r"[ACGTN]+", f[3]) or not re.fullmatch(r"[ACGTN]+", f[4]):
            return False
        if abs(len(f[3])-len(f[4])) >= 50:
            return False
        return not any(item.split("=",1)[0] == "SVTYPE" for item in f[7].split(";"))
    with open(source) as fi, open(output, "w") as fo, contextlib.ExitStack() as stack:
        af = stack.enter_context(open(audit,"w")) if audit else None
        if af: af.write("chrom\tpos\tref\talt\tkept_ID\tdropped_ID\tGT_or_phase_conflict\n")
        for line in fi:
            if line.startswith("#CHROM"):
                if rename is not None:
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) != 10: raise ValueError("Expected single-sample VCF")
                    fields[9] = rename; line = "\t".join(fields)+"\n"
                fo.write(line); break
            fo.write(line)
        previous = None
        for _, group in itertools.groupby(fi, key=lambda l: tuple(l.split("\t",2)[:2])):
            variants = collections.OrderedDict()
            for line in group:
                fields = line.rstrip("\n").split("\t");counts["input_records"] += 1
                position = (fields[0],int(fields[1]))
                if previous and position[0] == previous[0] and position[1] < previous[1]:
                    raise ValueError("Unsorted normalized VCF: "+str(source))
                previous = position
                if not allowed(fields):counts["SV_or_symbolic_removed"] += 1;continue
                key = tuple(fields[:2]+fields[3:5])
                variants.setdefault(key,[]).append(fields)
            for key, records in variants.items():
                # A unique allele has no competing record to rank. Avoid parsing
                # thousands of reference-panel genotypes merely to pick itself.
                kept = records[0] if len(records) == 1 else max(records,key=score)
                def gts(f):
                    k=f[8].split(":").index("GT")
                    return [x.split(":")[k] for x in f[9:]]
                for r in records:
                    if r is kept:continue
                    counts["duplicate_records_removed"] += 1
                    conflict = gts(r) != gts(kept)
                    counts["duplicate_GT_or_phase_conflicts"] += conflict
                    if af:af.write("\t".join(list(key)+[kept[2],r[2],str(int(conflict))])+"\n")
                fo.write("\t".join(kept)+"\n");counts["retained_records"] += 1
    return dict(counts)

def quality_read_results(source, output, args, snps_only=False):
    """Do not change read-backed phase, merely restrict its eligible evidence."""
    v = VCF(source)
    counts = collections.Counter()
    out = []
    for r in v.records.values():
        if not biallelic(r) or (snps_only and not r.snp):
            continue
        if r.fields[6] != "PASS" and not (args.allow_unfiltered and r.fields[6] == "."):
            continue
        gq = r.fmt.get("GQ", ".")
        if gq == "." and not args.allow_missing_gq:
            continue
        if gq != "." and (not math.isfinite(float(gq)) or float(gq) < args.min_gq):
            continue
        if r.orientation is not None:
            counts["phased_hets"] += 1
            counts["phased_hets_with_PS"] += r.ps is not None
        out.append(r)
    if not snps_only and not counts["phased_hets_with_PS"]:
        raise ValueError("No QC-passing phased heterozygotes with PS in "+str(source))
    write_vcf(output, v, out)
    return counts

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("observed")
    parser.add_argument("statistical")
    parser.add_argument("reads")
    parser.add_argument("output")
    parser.add_argument("min_gq", type=float)
    args = parser.parse_args()
    prefix = args.output.removesuffix(".vcf")
    observed, statistical = VCF(args.observed), VCF(args.statistical)
    quality_read_results(args.reads, prefix + ".reads.vcf",
        argparse.Namespace(allow_unfiltered=True, allow_missing_gq=False, min_gq=args.min_gq))
    read_vcf = VCF(prefix + ".reads.vcf")
    write_vcf(prefix + ".read_snps.vcf", read_vcf,
              [r for r in read_vcf.records.values() if r.snp])
    anchors = [r for r in observed.records.values() if r.snp and r.het
               and r.key in statistical.records and statistical.records[r.key].orientation is not None
               and statistical.records[r.key].het]
    if not anchors:
        write_vcf(args.output, observed, observed.records.values())
        return
    scaffold(argparse.Namespace(observed=args.observed, statistical=args.statistical,
        output=prefix + ".scaffold.vcf"))
    refine(argparse.Namespace(scaffold=prefix + ".scaffold.vcf", reads=prefix + ".read_snps.vcf",
        output=prefix + ".refined.vcf"))
    extend(argparse.Namespace(observed=args.observed, scaffold=prefix + ".refined.vcf",
        reads=prefix + ".reads.vcf", output=args.output))

if __name__ == "__main__":
    main()

