#!/usr/bin/env python3
"""Rebuild the pathway -> major_category table on the OFFICIAL rule, for the full
152-pathway set actually used by the Supp Fig 21 network.

Rules
-----
* Reactome: official topic from LowerLevelPathway2Topic_Human.txt. When a pathway
  carries several topics, the one nearest it in the official ReactomePathwaysRelation
  DAG wins (the stored README rule, which the previous `sorted(tops)[0]` took by
  alphabetical accident instead).
* KEGG: official br08901 L1>L2 hierarchy, resolved by KEGG ID.
* Hallmark: hand-curated (no official hierarchy exists), reused verbatim from the
  agreed proposal table.

Entries are exact copies of the previous 147-row table wherever the pathway is
unchanged, so this only edits what the official rule changes.
"""
import csv, json, collections, re

OUT      = "/media/dubai/home/limingshi/.arkexp/tmpworkspace/-media-dubai-home-limingshi"
OLD147   = "/media/london_A/limingshi/somatic/figure_data/supp_fig/Supp_Figure_21/input/12_Sul22a_b/left_panel_147_major_category.csv"
NATURE   = "/media/london_A/limingshi/somatic/Aging_analysis/_archive_20261202/RNA_age_gap_validation_20261024/results/nature_concordance_all/nature_human_aging_significant_classified.csv"
UNIVERSE = "/media/dubai/home/limingshi/bioage_vs_age_rnaseqc_20261110/results/pathway_universe.csv"
DEST     = "/media/london_A/limingshi/somatic/Aging_analysis/BioAge_embedding_20261202/SuppFig21_noBatch_20261205/figure/input/left_panel_152_major_category.csv"


def norm_k(s):
    return re.sub(r"[^A-Z0-9]+", "_", s.upper()).strip("_")


# ---------------- official Reactome ----------------
id2name, name2id = {}, collections.defaultdict(list)
for line in open(f"{OUT}/reactome_pathways.txt"):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 3 and f[2] == "Homo sapiens":
        rid, nm = f[0].strip(), f[1].strip()
        id2name[rid] = nm
        name2id[nm].append(rid)
        name2id[norm_k(nm)].append(rid)

PARENT = collections.defaultdict(list)
for line in open(f"{OUT}/reactome_rel.txt"):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 2 and f[0].startswith("R-HSA") and f[1].startswith("R-HSA"):
        PARENT[f[1].strip()].append(f[0].strip())

TOPIC = collections.defaultdict(set)
for line in open(f"{OUT}/reactome_topic.txt"):
    f = line.rstrip("\n").split("\t")
    if len(f) < 5 or f[0] == "SubPathwayID" or f[4].strip() != "Homo sapiens":
        continue
    TOPIC[f[0].strip()].add(f[3].strip())

REACTOME_MAJOR = {
    "Cell Cycle": "Cell cycle and proliferation",
    "DNA Replication": "DNA replication, repair and chromatin",
    "DNA Repair": "DNA replication, repair and chromatin",
    "Chromatin organization": "DNA replication, repair and chromatin",
    "Signal Transduction": "Signal transduction",
    "Immune System": "Immune and inflammatory response",
    "Metabolism": "Metabolism",
    "Gene expression (Transcription)": "Transcription and gene regulation",
    "Metabolism of proteins": "Translation and protein homeostasis",
    "Metabolism of RNA": "Translation and protein homeostasis",
    "Developmental Biology": "Development and ECM",
    "Extracellular matrix organization": "Development and ECM",
    "Cellular responses to stimuli": "Cellular stress and homeostasis",
    "Disease": "Disease-associated",
    "Hemostasis": "Other cellular processes",
    "Vesicle-mediated transport": "Other cellular processes",
    "Circadian clock": "Other cellular processes",
    "Reproduction": "Other cellular processes",
    "Transport of small molecules": "Other cellular processes",
    "Muscle contraction": "Other cellular processes",
    "Cell-Cell communication": "Other cellular processes",
    "Programmed Cell Death": "Cellular stress and homeostasis",
    "Autophagy": "Cellular stress and homeostasis",
    "Organelle biogenesis and maintenance": "Other cellular processes",
}


def topic_distance(rid, target):
    """Shortest graph distance from rid up the official DAG to a node named target."""
    if id2name.get(rid) == target:
        return 0
    seen = {rid}
    frontier = [rid]
    d = 0
    while frontier and d < 60:
        nxt = []
        for x in frontier:
            for p in PARENT.get(x, []):
                if p in seen:
                    continue
                seen.add(p)
                if id2name.get(p) == target:
                    return d + 1
                nxt.append(p)
        frontier = nxt
        d += 1
    return None


def nearest_major_topic(rid, topics):
    """Pick the topic nearest the pathway in the DAG; ties broken alphabetically so
    the result is deterministic."""
    scored = [(topic_distance(rid, t), t) for t in topics]
    if all(s is None for s, _ in scored):
        return sorted(topics)[0], None
    best = min((s, t) for s, t in scored if s is not None)
    return best[1], best[0]


def reactome_official(rid):
    """(official_category, chosen_topic, distance, source)"""
    if rid in TOPIC:
        tops = sorted(TOPIC[rid])
        chosen, dist = nearest_major_topic(rid, tops)
        return "; ".join(tops), chosen, dist, "LowerLevelPathway2Topic_Human.txt"
    nm = id2name[rid]
    if nm in REACTOME_MAJOR:
        if PARENT.get(rid):
            raise SystemExit(f"top-level pathway {nm} unexpectedly has parents")
        return nm, nm, 0, "self (Reactome top-level pathway)"
    # not in the topic file and not a recognised top level: walk the DAG
    seen = {rid}
    frontier = [rid]
    d = 0
    while frontier and d < 60:
        nxt = []
        for x in frontier:
            for p in PARENT.get(x, []):
                if p in seen:
                    continue
                seen.add(p)
                if id2name.get(p) in REACTOME_MAJOR:
                    nm2 = id2name[p]
                    return nm2, nm2, d + 1, "ReactomePathwaysRelation.txt (DAG ancestor)"
                nxt.append(p)
        frontier = nxt
        d += 1
    raise SystemExit("no major topic ancestor for " + rid)


# ---------------- official KEGG ----------------
kegg = json.load(open(f"{OUT}/kegg.json"))
KEGG_CLS = {}


def walk(node, path):
    nm = node.get("name", "").strip()
    if len(nm) > 6 and nm[:5].isdigit():
        KEGG_CLS["hsa" + nm[:5]] = path + [nm[6:].strip()]
        return
    for c in node.get("children", []):
        walk(c, path + [nm])


for m in kegg["children"]:
    walk(m, [])

KEGG_BY_NAME = {}
for line in open(f"{OUT}/kegg_hsa_list.txt"):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 2:
        KEGG_BY_NAME[norm_k(f[1].rsplit(" - Homo sapiens", 1)[0])] = f[0]

# MSigDB renamed these two relative to KEGG, so resolve by the official ID
KEGG_MANUAL = {"KEGG_LYSOSOME": "hsa04142", "KEGG_PARKINSONS_DISEASE": "hsa05012"}

KEGG_MAJOR = [
    (("Metabolism",), "Metabolism"),
    (("Genetic Information Processing", "Folding, sorting and degradation"),
     "Translation and protein homeostasis"),
    (("Genetic Information Processing", "Translation"), "Translation and protein homeostasis"),
    (("Genetic Information Processing", "Replication and repair"),
     "DNA replication, repair and chromatin"),
    (("Environmental Information Processing", "Signal transduction"), "Signal transduction"),
    (("Environmental Information Processing", "Signaling molecules and interaction"),
     "Signal transduction"),
    (("Cellular Processes", "Cell growth and death"), "Cell cycle and proliferation"),
    (("Cellular Processes", "Transport and catabolism"), "Other cellular processes"),
    (("Human Diseases",), "Disease-associated"),
    (("Organismal Systems", "Endocrine system"), "Signal transduction"),
    (("Organismal Systems", "Immune system"), "Other cellular processes"),
]


def kegg_id(pathway):
    if pathway in KEGG_MANUAL:
        return KEGG_MANUAL[pathway]
    stem = pathway[len("KEGG_"):]
    if stem in KEGG_BY_NAME:
        return KEGG_BY_NAME[stem]
    for k, v in KEGG_BY_NAME.items():
        if k.rstrip("S") == stem.rstrip("S"):
            return v
    raise SystemExit("unresolved KEGG pathway: " + pathway)


# ---------------- Hallmark: hand-curated, reused verbatim ----------------
old = list(csv.DictReader(open(OLD147)))
HALLMARK_MAJOR = {r["pathway"]: r["major_category"] for r in old if r["database"] == "HALLMARK"}

# ---------------- the pathway set actually plotted ----------------
sizes = collections.Counter()
for r in csv.DictReader(open(UNIVERSE)):
    sizes[r["gs_name"]] += 1
nature = {r["gs_name"] for r in csv.DictReader(open(NATURE))}
PATHWAYS = sorted(p for p in nature if sizes[p] > 0)
assert len(PATHWAYS) == 152, len(PATHWAYS)

old_by_path = {r["pathway"]: r for r in old}

recs, notes = [], []
for p in PATHWAYS:
    if p.startswith("REACTOME_"):
        stem = p[len("REACTOME_"):]
        cands = name2id.get(norm_k(stem)) or name2id.get(
            norm_k(stem.replace("PROTEINS_", "PROTEIN_")))
        assert cands, p
        rid = cands[0]
        official, chosen, dist, src = reactome_official(rid)
        major = REACTOME_MAJOR[chosen]
        if src != "LowerLevelPathway2Topic_Human.txt":
            notes.append((p, rid, official, src))
        recs.append([p, "REACTOME", rid, official, major, None])
    elif p.startswith("KEGG_"):
        kid = kegg_id(p)
        cls = [c for c in KEGG_CLS[kid] if c]
        official = " > ".join(cls)
        major = next(v for key, v in KEGG_MAJOR if cls[: len(key)] == list(key))
        recs.append([p, "KEGG", kid, official, major, None])
    elif p.startswith("HALLMARK_"):
        recs.append([p, "HALLMARK", "",
                     "Not applicable (Hallmark, no KEGG/Reactome hierarchy)",
                     HALLMARK_MAJOR[p], None])
    else:
        raise SystemExit("unexpected database: " + p)

# ---------------- tissue coverage, taken from the previous table ----------------
# The coverage counts describe the old 9-tissue analysis, not this figure, and are
# carried over only for provenance.
MISSING_COVERAGE = {
    "REACTOME_CELL_CYCLE": (6, 6, 0), "REACTOME_CELL_CYCLE_MITOTIC": (6, 6, 0),
    "REACTOME_METABOLISM_OF_LIPIDS": (2, 1, 1), "REACTOME_METABOLISM_OF_RNA": (6, 6, 0),
    "REACTOME_REGULATION_OF_HMOX1_EXPRESSION_AND_ACTIVITY": (0, 0, 0),
}
for r in recs:
    prev = old_by_path.get(r[0])
    if prev:
        r[5] = (int(prev["n_tissues_significant"]), int(prev["n_tissue_up"]),
                int(prev["n_tissue_down"]))
    elif r[0] in MISSING_COVERAGE:
        r[5] = MISSING_COVERAGE[r[0]]
    else:
        raise SystemExit("no coverage for " + r[0])

major_n = collections.Counter(r[4] for r in recs)
order = [m for m, _ in sorted(major_n.items(), key=lambda x: (-x[1], x[0]))]
rank = {m: i + 1 for i, m in enumerate(order)}

out_rows = []
for p, db, oid, off, major, (nt, u, d) in recs:
    out_rows.append([p, db, oid, off, major, rank[major], nt, u, d])
out_rows.sort(key=lambda x: (x[5], -x[6], x[0]))

with open(DEST, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["pathway", "database", "official_id", "official_category", "major_category",
                "major_rank", "n_tissues_significant", "n_tissue_up", "n_tissue_down"])
    w.writerows(out_rows)

# ---------------- report ----------------
print(f"written: {DEST}  ({len(out_rows)} rows)")
print("\nmajor category totals (152 pathways, ordered by count):")
for m in order:
    print(f"  {rank[m]:2d}. {m:38s} {major_n[m]:3d}")

print("\nofficial-category paths that are NOT from the topic file:")
for n in notes:
    print("  ", n[0], n[1], "->", n[2], "|", n[3])

print("\nrows whose major_category changed vs the 147 table:")
changed = [(r[0], old_by_path[r[0]]["major_category"], r[4]) for r in recs
           if r[0] in old_by_path and old_by_path[r[0]]["major_category"] != r[4]]
for p, a, b in changed:
    print(f"  {p:58s} {a:36s} -> {b}")
print(f"  total changed: {len(changed)}")
print("\nrows newly added (absent from the 147 table):")
for r in recs:
    if r[0] not in old_by_path:
        print(f"  {r[0]:58s} -> {r[4]}")
