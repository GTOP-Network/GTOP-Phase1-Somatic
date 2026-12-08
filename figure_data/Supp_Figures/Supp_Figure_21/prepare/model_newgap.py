#!/usr/bin/env python3
"""Recompute per-tissue partial Spearman(gene, age gap) with the 2026-12-07 age-gap
table, keeping the existing expression normalisation and covariate model.

Model: gap ~ age + RIN + log10(unique mapped reads); no sequencing batch (the
9-tissue coverage requires dropping it, see the README). Identical in structure to
scripts/model_nobatch.py, so only the gap column changes.
"""
import numpy as np, pandas as pd
from scipy.stats import rankdata
from pathlib import Path
import sys

WORK   = Path("/media/dubai/home/limingshi/.arkexp/tmpworkspace/-media-dubai-home-limingshi/rerun")
SRC    = Path("/media/london_A/limingshi/somatic/Aging_analysis/BioAge_embedding_20261202/SuppFig21_covariate_20261205/data")
EXPR   = Path("/media/dubai/home/limingshi/bioage_vs_age_rnaseqc_20261110")
T9 = ["Adrenal_Gland", "Gallbladder", "Heart", "Liver", "Lung", "Muscle",
      "Pancreas", "Skin", "Whole_Blood"]

gapmap = pd.read_csv(WORK / "gap_mapped_289.csv")
cov = pd.read_csv(SRC / "sample_metadata_aligned.csv")
cov["log_uniq"] = np.log10(cov.unique_reads.astype(float))


def design(d, cont, cat):
    parts = [np.ones((len(d), 1))]
    for c in cont:
        parts.append(rankdata(d[c].to_numpy(float))[:, None])
    for c in cat:
        if d[c].nunique() > 1:
            parts.append(pd.get_dummies(d[c].astype(str), drop_first=True, dtype=float).to_numpy())
    return np.column_stack(parts)


def partial_rho(X, y, C):
    U, _, _ = np.linalg.svd(C, full_matrices=False)
    rk = int(np.linalg.matrix_rank(C))
    Q = U[:, :rk]
    ry = rankdata(y)
    R = rankdata(X, axis=0)
    er = ry - Q @ (Q.T @ ry)
    eR = R - Q @ (Q.T @ R)
    den = np.linalg.norm(er) * np.linalg.norm(eR, axis=0)
    return np.divide(er @ eR, den, out=np.full(R.shape[1], np.nan), where=den > 1e-10), rk


MODELS = {
    "gap_noBatch":     (["age", "rin_mean", "log_uniq"], []),
    "gap_noBatch_sex": (["age", "rin_mean", "log_uniq"], ["sex"]),
}

diag = []
for T in T9:
    g = gapmap[gapmap.tissue == T].copy()
    # The expression matrices are indexed by the profile_id assigned in
    # sample_metadata_aligned.csv, which already matches the covariate rows one to
    # one. Join the new gap table on donor instead of on RNA sample names: the gap
    # table's sample_ids belong to a different 322-sample numbering.
    c = cov[cov.tissue_canonical == T].copy().reset_index(drop=True)
    g = g.merge(c[["donor", "profile_id"]], on="donor", how="inner", validate="one_to_one")
    assert len(g) == len(c), (T, len(g), len(c))
    # reorder the covariates to the gap table's donor order
    c = c.set_index("donor").loc[g["donor"]].reset_index()

    expr = pd.read_csv(EXPR / f"data/expr_B_{T}.tsv.gz", sep="\t", index_col=0)
    missing = [str(pid) for pid in g["profile_id"] if str(pid) not in expr.columns]
    if missing:
        raise SystemExit(f"{T}: {len(missing)} profile_ids missing: {missing[:5]}")
    X = expr[[str(pid) for pid in g["profile_id"]]].to_numpy(float).T
    Z = (X - X.mean(1, keepdims=True)) / X.std(1, ddof=1, keepdims=True)
    gap = g["gap"].to_numpy(float)

    out = {"gene_symbol": expr.index}
    for name, (cont, cat) in MODELS.items():
        C = design(c, cont, cat)
        rk = int(np.linalg.matrix_rank(C)); n = len(c); df = n - rk - 1
        if df < 3:
            out[name] = np.full(Z.shape[1], np.nan); est = False
        else:
            rho, _ = partial_rho(Z, gap, C); out[name] = rho; est = True
        diag.append(dict(tissue=T, model=name, n=n, rank_C=rk, df=df,
                         covariates="+".join(cont + cat), estimable=est))
    pd.DataFrame(out).to_csv(WORK / f"corr_{T}.csv", index=False)
    print(f"{T:16s} n={len(c):3d} rank={rk} df={n-rk-1} genes={Z.shape[1]}")

D = pd.DataFrame(diag)
D.to_csv(WORK / "model_diagnostics.csv", index=False)
print()
print(D[D.model == "gap_noBatch"].to_string(index=False))
print("\nestimable:", int(D[D.model == "gap_noBatch"].estimable.sum()), "/ 9")
