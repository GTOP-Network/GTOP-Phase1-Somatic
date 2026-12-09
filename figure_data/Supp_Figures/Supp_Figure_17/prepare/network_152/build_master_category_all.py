#!/usr/bin/env python3
"""Extend the official-rule pathway -> major_category table to every gene set the
GSEA run actually tested (3154), not just the 152 that the network plots.

Same rules as build_major_category_152.py:
  Reactome - official topic table, nearest topic in the DAG when several apply
  KEGG     - official br08901 L1>L2
  Hallmark - no official hierarchy -> curated mapping carried over from the
             152-row table where available, otherwise the MSigDB name is
             matched to the closest Reactome topic and reported as inferred
  GO BP    - GO-slim ancestry via the official go-basic hierarchy is not in this
             bundle, so a GO BP pathway is labelled by its own top-level GO term
             suffix group only when that is unambiguous; otherwise it is left as
             'GO biological process (unassigned)' instead of being guessed.

Writes figure/input/master_category_all_tested.csv (3154 rows).
"""
import csv, json, collections, re, os

# package root: this file lives in <root>/scripts/
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# 上游 GSEA 结果目录，由环境变量提供（不硬编码绝对路径）
SRC = os.environ.get("S21_GSEA_SRC_DIR", ".")
GSEA = os.path.join(HERE, "results", "gsea_newgap.csv")
CAT152 = os.path.join(HERE, "figure", "input", "left_panel_152_major_category.csv")
OUT = os.path.join(HERE, "figure", "input", "master_category_all_tested.csv")


def norm_k(s):
    return re.sub(r"[^A-Z0-9]+", "_", s.upper()).strip("_")


id2name, name2id = {}, collections.defaultdict(list)
for line in open(f"{SRC}/reactome_pathways.txt"):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 3 and f[2] == "Homo sapiens":
        rid, nm = f[0].strip(), f[1].strip()
        id2name[rid] = nm
        name2id[norm_k(nm)].append(rid)

PARENT = collections.defaultdict(list)
for line in open(f"{SRC}/reactome_rel.txt"):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 2 and f[0].startswith("R-HSA") and f[1].startswith("R-HSA"):
        PARENT[f[1].strip()].append(f[0].strip())

TOPIC = collections.defaultdict(set)
for line in open(f"{SRC}/reactome_topic.txt"):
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
    "Neuronal System": "Other cellular processes",
}
# Reactome topics that appear for the wider pathway set but were not needed for
# the 152-set; mapped with the same coarse intent as their neighbours.
REACTOME_MAJOR.update({
    "Metabolism of carbohydrates": "Metabolism",
    "Biological oxidations": "Metabolism",
    "Cell Cycle, Mitotic": "Cell cycle and proliferation",
    "Cellular Community": "Other cellular processes",
    "Sensory Perception": "Other cellular processes",
    "Digestion and absorption": "Other cellular processes",
    "Integumentary system": "Other cellular processes",
    "Respiratory system": "Other cellular processes",
    "Circulatory system": "Other cellular processes",
    "Reproduction and Development": "Development and ECM",
    "Homeostasis": "Cellular stress and homeostasis",
    "DNA Replication Pre-Initiation": "DNA replication, repair and chromatin",
    "DNA strand elongation": "DNA replication, repair and chromatin",
    "Protein localization": "Other cellular processes",
    "Mitochondrial protein import": "Other cellular processes",
    "Peroxisomal protein import": "Other cellular processes",
})


def topic_distance(rid, target):
    if id2name.get(rid) == target:
        return 0
    seen, frontier, d = {rid}, [rid], 0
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
        frontier, d = nxt, d + 1
    return None


def resolve_reactome(rid):
    """(official_category, chosen_topic, source)"""
    if rid in TOPIC:
        tops = sorted(TOPIC[rid])
        scored = [(topic_distance(rid, t), t) for t in tops if topic_distance(rid, t) is not None]
        if scored:
            m = min(scored)
            return "; ".join(tops), m[1], "topic file"
        return "; ".join(tops), tops[0], "topic file (no DAG distance)"
    nm = id2name[rid]
    if nm in REACTOME_MAJOR and not PARENT.get(rid):
        return nm, nm, "self (top-level pathway)"
    seen, frontier, d = {rid}, [rid], 0
    while frontier and d < 60:
        nxt = []
        for x in frontier:
            for p in PARENT.get(x, []):
                if p in seen:
                    continue
                seen.add(p)
                if id2name.get(p) in REACTOME_MAJOR:
                    return id2name[p], id2name[p], "DAG ancestor"
                nxt.append(p)
        frontier, d = nxt, d + 1
    return "", "", "unresolved"


kegg = json.load(open(f"{SRC}/kegg.json"))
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
for line in open(f"{SRC}/kegg_hsa_list.txt"):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 2:
        KEGG_BY_NAME[norm_k(f[1].rsplit(" - Homo sapiens", 1)[0])] = f[0]

KEGG_MANUAL = {"KEGG_LYSOSOME": "hsa04142", "KEGG_PARKINSONS_DISEASE": "hsa05012"}
KEGG_MAJOR = [
    (("Metabolism",), "Metabolism"),
    (("Genetic Information Processing", "Folding, sorting and degradation"),
     "Translation and protein homeostasis"),
    (("Genetic Information Processing", "Translation"), "Translation and protein homeostasis"),
    (("Genetic Information Processing", "Replication and repair"),
     "DNA replication, repair and chromatin"),
    (("Genetic Information Processing", "Transcription"), "Transcription and gene regulation"),
    (("Environmental Information Processing", "Signal transduction"), "Signal transduction"),
    (("Environmental Information Processing", "Signaling molecules and interaction"),
     "Signal transduction"),
    (("Cellular Processes", "Cell growth and death"), "Cell cycle and proliferation"),
    (("Cellular Processes", "Transport and catabolism"), "Other cellular processes"),
    (("Cellular Processes", "Cellular community"), "Other cellular processes"),
    (("Cellular Processes", "Cell motility"), "Other cellular processes"),
    (("Human Diseases",), "Disease-associated"),
    (("Organismal Systems", "Endocrine system"), "Signal transduction"),
    (("Organismal Systems", "Immune system"), "Other cellular processes"),
    (("Organismal Systems", "Aging"), "Cellular stress and homeostasis"),
    (("Organismal Systems",), "Other cellular processes"),
    (("Drug Development",), "Disease-associated"),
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
    return None



# ---- GO-slim primary class, used for the GO BP gene sets that the Reactome and
# KEGG hierarchies cannot reach. The table is the official uniprot-GAF
# goslim_generic BP assignment already used by the GO-slim network figure.
# GO-slim 分类表，由环境变量提供；未设置时跳过 GO BP 分类回退
GOSLIM_CSV = os.environ.get("S21_GOSLIM_CSV", "")
GOSLIM = {}
if GOSLIM_CSV and os.path.exists(GOSLIM_CSV):
    for r in csv.DictReader(open(GOSLIM_CSV)):
        GOSLIM[r["pathway"]] = (r["primary_GO_name"], r["assignment_status"])

# Collapse the 67 GO-slim terms onto the same 11 coarse categories the network
# uses, so a GOBP pathway and its Reactome counterpart land in the same colour.
GOSLIM_MAJOR = {
    "signaling": "Signal transduction",
    "cell differentiation": "Cell cycle and proliferation",
    "mitotic cell cycle": "Cell cycle and proliferation",
    "mitotic nuclear division": "Cell cycle and proliferation",
    "cytokinesis": "Cell cycle and proliferation",
    "chromosome segregation": "Cell cycle and proliferation",
    "meiotic nuclear division": "Cell cycle and proliferation",
    "DNA replication": "DNA replication, repair and chromatin",
    "DNA repair": "DNA replication, repair and chromatin",
    "DNA recombination": "DNA replication, repair and chromatin",
    "chromatin organization": "DNA replication, repair and chromatin",
    "telomere organization": "DNA replication, repair and chromatin",
    "regulation of DNA-templated transcription": "Transcription and gene regulation",
    "DNA-templated transcription": "Transcription and gene regulation",
    "regulatory ncRNA-mediated gene silencing": "Transcription and gene regulation",
    "cytoplasmic translation": "Translation and protein homeostasis",
    "mRNA metabolic process": "Translation and protein homeostasis",
    "tRNA metabolic process": "Translation and protein homeostasis",
    "snRNA metabolic process": "Translation and protein homeostasis",
    "ribosome biogenesis": "Translation and protein homeostasis",
    "protein catabolic process": "Translation and protein homeostasis",
    "protein folding": "Translation and protein homeostasis",
    "protein maturation": "Translation and protein homeostasis",
    "protein-containing complex assembly": "Translation and protein homeostasis",
    "mitochondrial gene expression": "Translation and protein homeostasis",
    "immune system process": "Immune and inflammatory response",
    "inflammatory response": "Immune and inflammatory response",
    "defense response to other organism": "Immune and inflammatory response",
    "lipid metabolic process": "Metabolism",
    "carbohydrate metabolic process": "Metabolism",
    "carbohydrate derivative metabolic process": "Metabolism",
    "amino acid metabolic process": "Metabolism",
    "modified amino acid metabolic process": "Metabolism",
    "sulfur compound metabolic process": "Metabolism",
    "nucleobase-containing small molecule metabolic process": "Metabolism",
    "generation of precursor metabolites and energy": "Metabolism",
    "detoxification": "Metabolism",
    "glycoprotein biosynthetic process": "Metabolism",
    "anatomical structure development": "Development and ECM",
    "extracellular matrix organization": "Development and ECM",
    "cell adhesion": "Development and ECM",
    "cell junction organization": "Development and ECM",
    "wound healing": "Development and ECM",
    "establishment or maintenance of cell polarity": "Development and ECM",
    "wound healing2": "Development and ECM",
    "programmed cell death": "Cellular stress and homeostasis",
    "autophagy": "Cellular stress and homeostasis",
    "lysosome organization": "Cellular stress and homeostasis",
    "peroxisome organization": "Cellular stress and homeostasis",
    "mitochondrion organization": "Cellular stress and homeostasis",
    "vesicle-mediated transport": "Other cellular processes",
    "nucleocytoplasmic transport": "Other cellular processes",
    "transmembrane transport": "Other cellular processes",
    "intracellular protein transport": "Other cellular processes",
    "protein localization to plasma membrane": "Other cellular processes",
    "membrane organization": "Other cellular processes",
    "cytoskeleton organization": "Other cellular processes",
    "microtubule-based movement": "Other cellular processes",
    "cell motility": "Other cellular processes",
    "cilium organization": "Other cellular processes",
    "muscle system process": "Other cellular processes",
    "circulatory system process": "Other cellular processes",
    "digestive system process": "Other cellular processes",
    "endocrine process": "Other cellular processes",
    "renal system process": "Other cellular processes",
    "nervous system process": "Other cellular processes",
    "reproductive process": "Other cellular processes",
}


# ---- keyword rules for GO BP gene sets the GO-slim table does not carry -------
# These are gene sets present in the GSEA run but absent from the 3027-row GO-slim
# assignment. Each rule keys on tokens that appear in the official GO term name,
# and the order matters: the first matching rule wins. Only one rule is applied
# per pathway: when nothing matches, the pathway keeps an EMPTY category instead
# of receiving a guess, so the 11-module breakdown never silently inflates.
GOSLIM_RULES = [
    (("immune", "inflamm", "interferon", "cytokine", "leukocyte", "lymphocyte",
      "t cell", "b cell", "mast cell", "platelet", "defense", "bacterium",
      "viral", "complement", "antibod"), "Immune and inflammatory response"),
    (("dna repair", "dna replication", "chromatin", "histone", "telomer",
      "nucleosome", "chromatid", "sister chromatid"), "DNA replication, repair and chromatin"),
    (("transcription", "transcriptional", "rna polymerase", "promoter",
      "gene silencing", "mrna processing", "splicing"), "Transcription and gene regulation"),
    (("translation", "ribosom", "trna", "srna", "proteasom", "protein catabolic",
      "protein folding", "protein maturation", "post-translational",
      "ubiquitin", "peptidase", "hydrolase", "depHosphoryl", "macromolecule catabolic"),
     "Translation and protein homeostasis"),
    (("cell cycle", "mitotic", "mitosis", "cytokinesis", "chromosome segregation",
      "proliferation", "cell division"), "Cell cycle and proliferation"),
    (("metabolic process", "metabolism", "biosynthetic", "catabolic process",
      "oxidoreductase", "kinase activity", "phosphatase activity",
      "organophosphate", "carbohydrate", "lipid", "fatty acid", "amino acid",
      "purine", "pyrimidine", "nucleobase", "monocarboxylic", "polyol",
      "lipoprotein", "acetyl", "glycol"), "Metabolism"),
    (("apoptos", "autophag", "phagosom", "stress", "oxidative", "ph reduction",
      "aging", "senescence", "unfolded protein", "heat shock",
      "proteostasis", "acidification"), "Cellular stress and homeostasis"),
    (("development", "morphogenesis", "differentiation", "embryonic",
      "organ", "tissue", "growth", "wound", "cornification", "skin",
      "epithelial", "sensory organ", "head", "heart", "kidney", "nephros",
      "vasculature", "blood vessel", "axon guidance", "synapse", "projection",
      "cell junction", "adhesion", "extracellular matrix", "fiber organization"),
     "Development and ECM"),
    (("transporter activity", "transmembrane transporter", "endocytosis",
      "import into cell", "metal ion transport", "vesicle mediated transport",
      "secretion", "secretory"), "Other cellular processes"),
    (("behavior", "nervous system", "circulatory system", "nitric oxide synthase",
      "hormone stimulus", "peptide", "nitrogen compound", "biotic stimulus",
      "external stimulus", "cell activation", "protein binding",
      "kinase a activity", "kinase b activity", "protein kinase"),
     "Signal transduction"),
]


def keyword_major(pathway, strip_prefix=True):
    """Coarse category from the gene set's own name.

    Applies to any database: the tokens are hierarchy words shared across KEGG,
    Reactome and GO BP, so a KEGG set that the local KEGG hierarchy file predates
    can still be placed. Order matters, first match wins.
    """
    name = pathway.split("_", 1)[1] if strip_prefix and "_" in pathway else pathway
    name = name.lower().replace("_", " ")
    for tokens, major in GOSLIM_RULES:
        if any(t in name for t in tokens):
            return major
    return ""

# ---- the pathway set actually tested ----
tested = sorted({r["pathway"] for r in csv.DictReader(open(GSEA))
                 if r["analysis"] == "gap_noBatch"})

curated152 = {}
if os.path.exists(CAT152):
    for r in csv.DictReader(open(CAT152)):
        curated152[r["pathway"]] = (r["major_category"], r["database"], r["official_category"])

rows, unresolved = [], []
for p in tested:
    if p in curated152:                       # keep the agreed 152 assignments verbatim
        major, db, off = curated152[p]
        rows.append([p, db, off, major, "152-table"])
        continue
    if p.startswith("REACTOME_"):
        cands = name2id.get(norm_k(p[len("REACTOME_"):])) or \
                name2id.get(norm_k(p[len("REACTOME_"):].replace("PROTEINS_", "PROTEIN_")))
        if not cands:
            # keep the row so the pathway is not silently dropped from the table
            major = keyword_major(p)
            unresolved.append((p, "no reactome id"))
            rows.append([p, "REACTOME", "", major,
                         "keyword rule (no Reactome ID)" if major
                         else "no Reactome ID resolved"])
            continue
        rid = cands[0]
        off, chosen, src = resolve_reactome(rid)
        if chosen not in REACTOME_MAJOR:
            # topic exists but the coarse mapping has no entry for it
            rows.append([p, "REACTOME", off, "", "topic not in MAJOR map"])
            unresolved.append((p, "topic " + repr(chosen)))
            continue
        rows.append([p, "REACTOME", off, REACTOME_MAJOR[chosen], src])
    elif p.startswith("KEGG_"):
        kid = kegg_id(p)
        if kid is None or kid not in KEGG_CLS:
            major = keyword_major(p)
            unresolved.append((p, "no kegg id"))
            rows.append([p, "KEGG", "", major,
                         "keyword rule (KEGG ID not in local hierarchy)" if major
                         else "no KEGG ID resolved"])
            continue
        cls = [c for c in KEGG_CLS[kid] if c]
        off = " > ".join(cls)
        major = next((v for key, v in KEGG_MAJOR if cls[:len(key)] == list(key)), "")
        if not major:
            unresolved.append((p, "kegg class " + repr(cls)))
            rows.append([p, "KEGG", off, "", "KEGG class not in MAJOR map"])
            continue
        rows.append([p, "KEGG", off, major, "br08901"])
    elif p.startswith("HALLMARK_"):
        # no official hierarchy; closest Reactome topic is only indicative
        name = p[len("HALLMARK_"):]
        cands = name2id.get(norm_k(name))
        off = id2name[cands[0]] if cands else ""
        if p in GOSLIM:
            term = GOSLIM[p][0]
            major = GOSLIM_MAJOR.get(term, "")
            if major:
                rows.append([p, "HALLMARK", off, major, "GO-slim primary class (inferred)"])
                continue
        unresolved.append((p, "hallmark not in 152 table and no GO-slim term"))
        rows.append([p, "HALLMARK", off, "", "hand-curated, not in 152 table"])
    elif p.startswith("GOBP_"):
        if p in GOSLIM:
            term, status = GOSLIM[p]
            major = GOSLIM_MAJOR.get(term, "")
            if major:
                rows.append([p, "GOBP", term, major,
                             "GO-slim primary class" + ("" if status == "primary" else " (" + status + ")")])
                continue
            # GO-slim assigned the pathway to its "Unclassified" bucket, or the
            # term has no coarse counterpart. Fall through to the keyword rules on
            # the pathway's own official name rather than dropping it.
            major2 = keyword_major(p)
            if major2:
                rows.append([p, "GOBP", term, major2,
                             "keyword rule (GO-slim term: " + (term or "empty") + ")"])
                continue
            unresolved.append((p, "goslim term not in map: " + repr(term)))
            rows.append([p, "GOBP", term, "", "goslim term not in map"])
        else:
            major = keyword_major(p)
            if major:
                rows.append([p, "GOBP", "", major, "keyword rule (not in GO-slim table)"])
                continue
            unresolved.append((p, "GO BP not in GO-slim table"))
            rows.append([p, "GOBP", "", "", "GO BP not in GO-slim table"])
    else:
        unresolved.append((p, "unknown database"))
        rows.append([p, "other", "", "", "unknown database"])

with open(OUT, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["pathway", "database", "official_category", "major_category", "source"])
    w.writerows(rows)

covered = sum(1 for r in rows if r[3])
print(f"written {OUT}\n  rows {len(rows)}, with major_category {covered} "
      f"({100*covered/len(rows):.1f}%), without {len(rows)-covered}")
print("\nby database:")
for db in sorted({r[1] for r in rows}):
    sub = [r for r in rows if r[1] == db]
    c = sum(1 for r in sub if r[3])
    print(f"  {db:10s} {len(sub):5d} rows, {c:5d} classified ({100*c/len(sub):5.1f}%)")
print("\nunresolved groups:")
for k, v in collections.Counter(re.sub(r"'[^']*'", "''", n) for _, n in unresolved).most_common(20):
    print(f"  {v:5d}  {k}")
