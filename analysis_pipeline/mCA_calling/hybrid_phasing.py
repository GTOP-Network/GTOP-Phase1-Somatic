#!/usr/bin/env python3
"""Read-backed phase constraints refine statistical SNP anchors and extend to observed indels."""
import argparse, bisect, collections, contextlib, dataclasses, gzip, itertools, math, re, subprocess, sys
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

# ---- 1. Genotype-concordant statistical SNP anchors ----
def scaffold(args):
    observed, statistical = VCF(args.observed), VCF(args.statistical)
    if observed.sample != statistical.sample:
        raise ValueError("Observed and statistical sample names differ")
    anchors = []
    for key, original in observed.records.items():
        other = statistical.records.get(key)
        if not original.snp or not original.het or other is None:
            continue
        if not other.het or other.orientation is None:
            continue
        row = original.copy()
        row.unphase()
        row.phase(other.orientation)
        row.flag("PHASE_SCAFFOLD")
        row.fmt["HPSRC"] = "STAT"
        anchors.append(row)
    if not anchors:
        raise ValueError("No concordant phased scaffold heterozygotes")
    write_vcf(args.output, observed, anchors)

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

# ---- 2. Read-backed constraints take priority over statistical edges ----
def refine(args):
    base, reads = VCF(args.scaffold), VCF(args.reads)
    if base.sample != reads.sample:
        raise ValueError("Scaffold and read-backed sample names differ")
    keys = sorted(base.records, key=lambda key: (key[1], key[2], key[3]))
    dsu, previous_by_ps = ParityDSU(len(keys)), {}
    for i, key in enumerate(keys):
        row, read = base.records[key], reads.records.get(key)
        if row.orientation is None:
            raise ValueError(f"Nonphased scaffold anchor: {key}")
        if read is None or read.orientation is None or read.ps is None:
            continue
        if sorted(read.alleles) != sorted(row.alleles):
            continue
        if read.ps in previous_by_ps:
            previous_i, previous_read = previous_by_ps[read.ps]
            if not dsu.join(previous_i, i, previous_read.orientation ^ read.orientation):
                raise ValueError("Inconsistent read-backed parity constraints")
        previous_by_ps[read.ps] = (i, read)
    for i in range(1, len(keys)):
        left, right = base.records[keys[i - 1]], base.records[keys[i]]
        dsu.join(i - 1, i, left.orientation ^ right.orientation)
    roots, result = {}, []
    for i, key in enumerate(keys):
        original, read = base.records[key], reads.records.get(key)
        root, parity = dsu.find(i)
        roots.setdefault(root, original.orientation ^ parity)
        row = original.copy()
        row.unphase()
        row.phase(roots[root] ^ parity,
                  read.ps if read and read.orientation is not None else None)
        row.fmt["HPSRC"] = "REFINED_SCAFFOLD"
        result.append(row)
    write_vcf(args.output, base, result)

# ---- 3. Extend phase to observed heterozygotes; mask conflicting intervals ----
def extend(args):
    observed, scaffold_v, reads = VCF(args.observed), VCF(args.scaffold), VCF(args.reads)
    if len({observed.sample, scaffold_v.sample, reads.sample}) != 1:
        raise ValueError("Observed, scaffold and read-backed sample names differ")
    blocks = collections.defaultdict(list)
    for key, read in reads.records.items():
        row = observed.records.get(key)
        if (row and row.het and read.orientation is not None and read.ps is not None
                and sorted(row.alleles) == sorted(read.alleles)):
            blocks[read.ps].append((key, read))
    anchors_by_ps = {}
    for ps, members in blocks.items():
        anchors = []
        for key, read in members:
            anchor = scaffold_v.records.get(key)
            if anchor and anchor.orientation is not None:
                anchors.append((read.pos, anchor.orientation ^ read.orientation))
        anchors.sort()
        anchors_by_ps[ps] = ([pos for pos, _ in anchors], [flip for _, flip in anchors])
    result = []
    for key, original in observed.records.items():
        row, read, anchor = original.copy(), reads.records.get(key), scaffold_v.records.get(key)
        row.unphase()
        status = "NOT_HETEROZYGOUS"
        if anchor is not None:
            if not original.het or anchor.orientation is None:
                raise ValueError(f"Invalid scaffold anchor: {key}")
            row.phase(anchor.orientation, read.ps if read and read.orientation is not None else anchor.ps)
            row.flag("PHASE_SCAFFOLD")
            status = "REFINED_SCAFFOLD"
        elif original.het:
            status = "NO_READ_PHASE"
            if read and sorted(x for x in read.alleles if x is not None) != [0, 1]:
                status = "READ_GENOTYPE_DISCORDANT"
            elif read and read.orientation is not None and read.ps is not None:
                positions, flips = anchors_by_ps.get(read.ps, ([], []))
                status = "UNANCHORED_READ_BLOCK"
                if positions:
                    i = bisect.bisect_right(positions, row.pos)
                    if i and i < len(positions) and flips[i - 1] != flips[i]:
                        status = "MASKED_SWITCH_INTERVAL"
                    else:
                        row.phase(read.orientation ^ (flips[i - 1] if i else flips[0]), read.ps)
                        status = "READ_ANCHORED"
        row.fmt["HPSRC"] = status
        allele_order = lambda value: -1 if value is None else value
        assert sorted(row.alleles, key=allele_order) == sorted(original.alleles, key=allele_order)
        result.append(row)
    if not any(row.orientation is not None for row in result):
        raise ValueError("Final output has no globally anchored heterozygotes")
    write_vcf(args.output, observed, result)

# ---- 4. Keep one observed small-variant record per allele ----
def clean_variant_vcf(source, output):
    def number(value):
        try:
            value = float(value)
            return value if math.isfinite(value) else -1.0
        except (TypeError, ValueError):
            return -1.0

    def score(fields):
        cells = [dict(zip(fields[8].split(":"), cell.split(":"))) for cell in fields[9:]]
        complete = sum(bool(re.fullmatch(r"[01][/|][01]|[01]", cell.get("GT", "."))) for cell in cells)
        info = dict(item.split("=", 1) for item in fields[7].split(";") if "=" in item)
        mean = lambda field: sum(number(cell.get(field)) for cell in cells) / max(1, len(cells))
        return complete, mean("GQ"), number(info.get("DR2")), mean("DP")

    with open(source) as incoming, open(output, "w") as outgoing:
        for line in incoming:
            outgoing.write(line)
            if line.startswith("#CHROM"):
                break
        previous = None
        for _, group in itertools.groupby(incoming, key=lambda line: tuple(line.split("\t", 2)[:2])):
            variants = collections.OrderedDict()
            for line in group:
                fields = line.rstrip("\n").split("\t")
                position = (fields[0], int(fields[1]))
                if previous and position[0] == previous[0] and position[1] < previous[1]:
                    raise ValueError("Unsorted normalized VCF: " + str(source))
                previous = position
                if (not re.fullmatch(r"[ACGTN]+", fields[3])
                        or not re.fullmatch(r"[ACGTN]+", fields[4])
                        or abs(len(fields[3]) - len(fields[4])) >= 50
                        or any(item.split("=", 1)[0] == "SVTYPE" for item in fields[7].split(";"))):
                    continue
                variants.setdefault(tuple(fields[:2] + fields[3:5]), []).append(fields)
            for records in variants.values():
                kept = records[0] if len(records) == 1 else max(records, key=score)
                outgoing.write("\t".join(kept) + "\n")

def quality_read_results(source, output, min_gq):
    variants = VCF(source)
    result = []
    for row in variants.records.values():
        if not biallelic(row) or row.fields[6] not in ("PASS", "."):
            continue
        gq = row.fmt.get("GQ", ".")
        if gq == "." or not math.isfinite(float(gq)) or float(gq) < min_gq:
            continue
        result.append(row)
    if not any(row.orientation is not None and row.ps is not None for row in result):
        raise ValueError("No QC-passing phased heterozygotes with PS in " + str(source))
    write_vcf(output, variants, result)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("observed")
    parser.add_argument("statistical")
    parser.add_argument("reads")
    parser.add_argument("output")
    parser.add_argument("min_gq", type=float)
    args = parser.parse_args()
    prefix = args.output.removesuffix(".vcf")
    statistical_file = prefix + ".statistical.clean.vcf"
    clean_variant_vcf(args.statistical, statistical_file)
    args.statistical = statistical_file
    observed, statistical = VCF(args.observed), VCF(args.statistical)
    quality_read_results(args.reads, prefix + ".reads.vcf", args.min_gq)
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

