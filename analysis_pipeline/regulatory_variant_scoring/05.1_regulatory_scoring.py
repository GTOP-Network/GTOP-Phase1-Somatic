#!/usr/bin/env python3
import json
import math
import re
import sys
from functools import lru_cache
from pathlib import Path
import pandas as pd
import pysam

mutation_file, alpha_file, promoter_file, sei_file, resource, out, motif_file = sys.argv[1:]
d = pd.read_csv(mutation_file)
d = d[(d["sample"] != "BK161-0378") &
      d["mutation_origin_detail"].str.contains("share|hg38", na=False)].copy()
d = d.dropna(subset=["hg38_chr", "hg38_pos", "hg38_ref", "hg38_alt"])
d["hg38_chr"] = "chr" + d["hg38_chr"].astype(str).str.removeprefix("chr")
d["hg38_pos"] = d["hg38_pos"].astype(int)
d["mutation_key"] = d[["hg38_chr", "hg38_pos", "hg38_ref", "hg38_alt"]].astype(str).agg("_".join, axis=1)
TISSUE_ALIAS = {'Abdominal_aorta': 'abdominal_aorta',
 'Adipose': 'adipose',
 'Aortic_Arch': 'aortic_arch',
 'Colon': 'colon',
 'Common_Iliac_Artery': 'common_iliac_artery',
 'Diaphragm': 'diaphragm',
 'Esophagus': 'esophagus',
 'Lung': 'lung',
 'Lymph_node': 'lymph_node',
 'Ovary': 'ovary',
 'Prostate': 'prostate',
 'Small_Intestine': 'small_intestine',
 'Spleen': 'spleen',
 'Stomach': 'stomach',
 'Thoracic_Aorta': 'thoracic_aorta',
 'Trachea': 'trachea',
 'Uterus': 'uterus',
 'Whole_Blood': 'whole_blood',
 'Adrenal_Gland': 'adrenal_gland',
 'Gallbladder': 'gallbladder',
 'Heart': 'heart',
 'Heart_Left_Atrium': 'heart',
 'Heart_Left_Ventricle': 'heart',
 'Heart_Mitral_Valve': 'heart',
 'Heart_Right_Atrium': 'heart',
 'Heart_Right_Ventricle': 'heart',
 'Heart_Tricuspid_Valve': 'heart',
 'Liver': 'liver',
 'Lung_Apex': 'lung',
 'Lung_Base': 'lung',
 'Muscle': 'muscle',
 'Pancreas': 'pancreas',
 'Pancreas_Body': 'pancreas',
 'Pancreas_Head': 'pancreas',
 'Pancreas_Tail': 'pancreas',
 'Skin': 'skin'}
TISSUE_RESOURCE_ALIAS = {'Heart_Left_Atrium': 'Heart',
 'Heart_Left_Ventricle': 'Heart',
 'Heart_Mitral_Valve': 'Heart',
 'Heart_Right_Atrium': 'Heart',
 'Heart_Right_Ventricle': 'Heart',
 'Heart_Tricuspid_Valve': 'Heart',
 'Lung_Apex': 'Lung',
 'Lung_Base': 'Lung',
 'Pancreas_Body': 'Pancreas',
 'Pancreas_Head': 'Pancreas',
 'Pancreas_Tail': 'Pancreas'}

def number(value):
    try:
        x = float(value)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None

def retain_best(lookup, key, gene, value):
    value = number(value)
    if value is not None and str(gene).strip().lower() not in {"", ".", "na", "nan"}:
        previous = lookup.setdefault(key, {}).get(gene)
        if previous is None or abs(value) > abs(previous):
            lookup[key][gene] = value

alpha, promoter, sei = {}, {}, {}
for row in pd.read_csv(alpha_file, sep="\t").itertuples(index=False):
    if str(row.output_type).upper() == "RNA_SEQ":
        retain_best(alpha, (row.variant_id, row.Tissue), row.gene_name, row.quantile_score)
for row in pd.read_csv(promoter_file, sep="\t").to_dict("records"):
    key = f"chr{str(row['chr']).removeprefix('chr')}_{int(row['pos'])}_{row['ref']}_{row['alt']}"
    details = row.get("promoterAI_annotations")
    annotations = json.loads(details) if isinstance(details, str) and details not in {".", "NA", ""} else []
    for item in annotations or [{"gene": row["promoterAI_gene"], "promoterAI": row["promoterAI"]}]:
        retain_best(promoter, key, item.get("gene"), item.get("promoterAI"))
table = pd.read_csv(sei_file, sep="\t")
class_columns = [c for c in table if re.match(r"^(?:PC\d+|L\d+|TN\d+|E\d+|TF\d+|HET\d+|P|CTCF)(?:\s|$)", c)]
for row in table.to_dict("records"):
    if "mutation_key" in row:
        key = str(row["mutation_key"]).replace("/", "_")
        chrom, pos, ref, alt = key.rsplit("_", 3)
        key = f"chr{chrom.removeprefix('chr')}_{int(pos)}_{ref}_{alt}"
    else:
        chrom = str(row.get("chrom", row.get("chr"))).removeprefix("chr")
        key = f"chr{chrom}_{int(row['pos'])}_{row['ref']}_{row['alt']}"
    for name in class_columns:
        value = number(row[name])
        if value is not None and (key not in sei or abs(value) > abs(sei[key][0])):
            sei[key] = (value, name)

@lru_cache(maxsize=None)
def track(path):
    return pysam.TabixFile(path) if Path(path).is_file() else None

def hits(path, chrom, pos):
    handle = track(path)
    if handle is None:
        return None
    return list(handle.fetch(chrom, pos - 1, pos)) if chrom in handle.contigs else []

def tfs(path, chrom, pos):
    records = hits(path, chrom, pos)
    return {tf.strip().upper() for line in records or []
            for tf in line.split("\t")[-1].replace("-human", "").replace(",_", ",").split(",")
            if tf.strip() and tf != "."}

motif_lookup = {}
for hit in pd.read_csv(motif_file, sep="\t").to_dict("records"):
    symbol = hit.get("geneSymbol")
    if isinstance(symbol, str) and symbol.strip():
        motif_lookup.setdefault(hit["SNP_id"], set()).update(
            tf.strip().upper() for tf in symbol.split(",") if tf.strip())

rows = []
for row in d.drop_duplicates(["mutation_key", "tissue"]).itertuples(index=False):
    chrom, pos, key, tissue = row.hg38_chr, row.hg38_pos, row.mutation_key, row.tissue
    open_tissue = TISSUE_ALIAS.get(tissue, tissue).lower()
    footprint_tissue = TISSUE_RESOURCE_ALIAS.get(tissue, tissue)
    variant_id = f"{chrom}:{pos}:{row.hg38_ref}>{row.hg38_alt}"
    a = alpha.get((variant_id, tissue), {})
    p = promoter.get(key, {})
    genes = {g for g, score in a.items() if abs(score) > 0.99} | set(p)
    if not genes and a:
        genes = {min(a, key=lambda gene: (-abs(a[gene]), gene))}
    motif = motif_lookup.get(f"{chrom}:{pos}:{row.hg38_ref}:{row.hg38_alt}", set())
    chip = tfs(f"{resource}/TF_chip/TF_merged.high_confidence.bed.gz", chrom, pos)
    foot = tfs(f"{resource}/footprint/tissue/{footprint_tissue}.sort.bed.gz", chrom, pos)
    tf_score = 3 if motif & chip & foot else 2 if motif & (chip | foot) else int(bool(motif))
    atac = hits(f"{resource}/tissue/ATAC/{open_tissue}.bed.gz", chrom, pos)
    dnase = hits(f"{resource}/tissue/DNase/{open_tissue}.bed.gz", chrom, pos)
    open_score = int(bool(atac) or bool(dnase))
    sei_value, sei_class = sei.get(key, (None, None))
    for gene in sorted(genes) or [None]:
        promoter_value, alpha_value = p.get(gene), a.get(gene)
        score_t = tf_score + open_score + int(promoter_value is not None and abs(promoter_value) >= 0.2)
        score_t += int(sei_value is not None and abs(sei_value) > 1.1)
        score_l = int(alpha_value is not None and abs(alpha_value) > 0.99)
        rows.append(dict(mutation_key=key, tissue=tissue, regulatory_gene=gene,
            TF_motif=",".join(sorted(motif)), TFBS=",".join(sorted(chip & motif)),
            TF_footprint=",".join(sorted(foot & motif)), TF_score=tf_score,
            in_ATAC=None if atac is None else int(bool(atac)),
            in_DNase=None if dnase is None else int(bool(dnase)),
            promoterAI=promoter_value, alphagenome_quantile_score=alpha_value,
            SEI_effect_score=sei_value, SEI_sequence_class=sei_class,
            Score_T=score_t, Score_L=score_l, Score_C=0, Soma_score=score_t + score_l))
scores = pd.DataFrame(rows)
scores.to_csv(f"{out}/regulatory_scores.tsv", sep="\t", index=False)
d.merge(scores, on=["mutation_key", "tissue"], how="left", validate="many_to_many").to_csv(
    f"{out}/regulatory_scores.with_donor.tsv", sep="\t", index=False)
# All candidate genes are retained. Conservation, enhancer-gene links, pLI
# and tissue-specific expression do not contribute points to this score.
