#!/usr/bin/env python3
"""Per-tissue significant-pathway NES/FDR tables from the age-gap GSEA run.

Source: results/gsea_newgap.csv (fgsea on the partial Spearman rho of every gene
with the donor-tissue age gap, model gap_noBatch = age + RIN + log10 unique reads).
Significance = BH-adjusted p (padj) < 0.05.

Outputs, all in results/tables/:
  tissue_pathway_NES_FDR_matrix.csv  one table: pathway rows x tissue columns,
                                     each filled cell is "NES (FDR)". Cells left
                                     blank are pathways not significant in that
                                     tissue.
  tissue_pathway_gsea_significant.csv  long format, one row per significant
                                       (tissue, pathway) pair, with NES, FDR and
                                       the full statistics for filtering.
  tissue_significant_summary.csv       per-tissue counts.
"""
import csv, collections, math, os

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GSEA = os.path.join(HERE, "results", "gsea_newgap.csv")
CAT152 = os.path.join(HERE, "figure", "input", "left_panel_152_major_category.csv")
OUT = os.path.join(HERE, "results", "tables")
os.makedirs(OUT, exist_ok=True)

MODEL = "gap_noBatch"
ALPHA = 0.05
TISSUES = ["Adrenal_Gland", "Gallbladder", "Heart", "Liver", "Lung",
           "Muscle", "Pancreas", "Skin", "Whole_Blood"]

# The 152-row table only covers the pathways the network plots. The significant
# set here spans every one of the 3154 gene sets the GSEA run tested, so the
# module label comes from the extended table built by build_master_category_all.py
# (official Reactome/KEGG hierarchies, GO-slim for GO BP, keyword rule for the
# ~1% that neither reaches). Pathways the extended table leaves blank keep an
# empty major_category rather than receiving a guess.
MASTER = os.path.join(HERE, "figure", "input", "master_category_all_tested.csv")
module = {}
if os.path.exists(MASTER):
    for r in csv.DictReader(open(MASTER)):
        module[r["pathway"]] = r["major_category"]
elif os.path.exists(CAT152):
    for r in csv.DictReader(open(CAT152)):
        module[r["pathway"]] = r["major_category"]


def database(p):
    for pfx in ("REACTOME_", "KEGG_", "HALLMARK_", "GOBP_", "GOMF_", "GOCC_"):
        if p.startswith(pfx):
            return pfx.rstrip("_")
    return "other"


print("reading", GSEA)
sig = []
for r in csv.DictReader(open(GSEA)):
    if r["analysis"] != MODEL:
        continue
    padj = float(r["padj"])
    if not (padj < ALPHA):
        continue
    nes = float(r["NES"])
    sig.append(dict(tissue=r["context"], pathway=r["pathway"], NES=nes,
                    FDR=padj, pval=float(r["pval"]), size=int(r["size"]),
                    direction="up" if nes > 0 else "down"))

print("significant (tissue, pathway) pairs:", len(sig))

per_path = collections.defaultdict(list)
for r in sig:
    per_path[r["pathway"]].append(r)
for p, rows in per_path.items():
    best = min(rows, key=lambda x: x["FDR"])
    for r in rows:
        r["n_tissues_significant"] = len({x["tissue"] for x in rows})
        r["best_tissue"] = best["tissue"]
        r["best_FDR_overall"] = best["FDR"]

# ---- long format ----
long_csv = os.path.join(OUT, "tissue_pathway_gsea_significant.csv")
cols = ["tissue", "pathway", "database", "major_category", "NES", "direction",
        "FDR", "pval", "size", "n_tissues_significant", "best_tissue",
        "best_FDR_overall"]
with open(long_csv, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(cols)
    for r in sorted(sig, key=lambda x: (TISSUES.index(x["tissue"]), x["FDR"])):
        w.writerow([r["tissue"], r["pathway"], database(r["pathway"]),
                    module.get(r["pathway"], ""), "%.6f" % r["NES"],
                    r["direction"], "%.6g" % r["FDR"], "%.6g" % r["pval"],
                    r["size"], r["n_tissues_significant"], r["best_tissue"],
                    "%.6g" % r["best_FDR_overall"]])

# ---- one-table matrix: pathway x tissue, cell = "NES (FDR)" ----
paths = sorted(per_path, key=lambda p: (-len(per_path[p]), min(x["FDR"] for x in per_path[p]), p))
cell = collections.defaultdict(dict)
for r in sig:
    cell[r["pathway"]][r["tissue"]] = "%+.2f (%.1e)" % (r["NES"], r["FDR"])

matrix_csv = os.path.join(OUT, "tissue_pathway_NES_FDR_matrix.csv")
with open(matrix_csv, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["pathway", "database", "major_category", "n_tissues_significant"]
               + TISSUES)
    for p in paths:
        w.writerow([p, database(p), module.get(p, ""), len(per_path[p])
                    ] + [cell[p].get(t, "") for t in TISSUES])

# ---- per-tissue summary ----
sum_csv = os.path.join(OUT, "tissue_significant_summary.csv")
with open(sum_csv, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["tissue", "n_significant", "n_up", "n_down",
                "median_FDR", "min_FDR", "median_abs_NES"])
    for t in TISSUES:
        rows = [r for r in sig if r["tissue"] == t]
        fdrs = sorted(r["FDR"] for r in rows)
        nes = sorted(abs(r["NES"]) for r in rows)
        med = fdrs[len(fdrs) // 2] if fdrs else float("nan")
        w.writerow([t, len(rows), sum(1 for r in rows if r["direction"] == "up"),
                    sum(1 for r in rows if r["direction"] == "down"),
                    "%.3g" % med, "%.3g" % min(fdrs),
                    "%.3f" % nes[len(nes) // 2]])

print("written:")
for p in (long_csv, matrix_csv, sum_csv):
    print("  ", p, os.path.getsize(p), "bytes")
print("\nunique pathways:", len(per_path))
print(open(sum_csv).read())
