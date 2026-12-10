#!/usr/bin/env python3
"""Module-tissue network, corrected to the reference panel's semantics.

Corrections applied after the user's review:
  * a pathway is a small plain dot - no colour, no size variation. The only
    coloured element is the enclosing module circle.
  * edges exist ONLY between a pathway and the tissue(s) in which that
    pathway is significant. There are no pathway-to-pathway edges.
  * module circle colour identifies the module; the circle is sized to enclose
    its member dots.

Data:
  nodes   SuppFig21_noBatch_20261205/figure/input/right_panel_network_nodes.csv
  links   figure/input/pathway_tissue_links.csv  (rebuilt from gsea_newgap.csv,
          analysis == gap_noBatch, padj < 0.05, restricted to the 142 pathways)
"""
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
# Keep text as real, editable text in the PDF. The matplotlib default
# (pdf.fonttype = 3) converts every glyph to a path, which Illustrator shows
# as outlined anchor points instead of editable text.
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

# This script lives in supp_fig/Supp_Figure_17/scripts/. Inputs come from
# ../input/network_152/ and the figure overwrites the network panel in the
# Supp_Figure_17 root.
HERE = Path(__file__).resolve().parent
SUPP = HERE.parent
IN = SUPP / "input" / "network_152"
FIG = SUPP
FIG.mkdir(parents=True, exist_ok=True)

MODULE_COLOR = {
    "Cell cycle and proliferation": "#6E8FB6",
    "Signal transduction": "#C88E7A",
    "Immune and inflammatory response": "#C5B36A",
    "DNA replication, repair and chromatin": "#8AAE85",
    "Metabolism": "#A08DBE",
    "Translation and protein homeostasis": "#7FB2AD",
    "Disease-associated": "#C790A6",
    "Other cellular processes": "#B0B0B0",
    "Cellular stress and homeostasis": "#D9A85F",
    "Development and ECM": "#9CBFD2",
    "Transcription and gene regulation": "#B9A88F",
}
MODULE_LABEL = {
    "Cell cycle and proliferation": "Cell cycle and\nproliferation",
    "Signal transduction": "Signal\ntransduction",
    "DNA replication, repair and chromatin": "DNA replication,\nrepair and chromatin",
    "Immune and inflammatory response": "Immune and\ninflammatory response",
    "Metabolism": "Metabolism",
    "Translation and protein homeostasis": "Translation and\nprotein homeostasis",
    "Other cellular processes": "Other cellular\nprocesses",
    "Disease-associated": "Disease-\nassociated",
    "Development and ECM": "Development\nand ECM",
    "Transcription and gene regulation": "Transcription and\ngene regulation",
    "Cellular stress and homeostasis": "Cellular stress\nand homeostasis",
}
TISSUE_COLOR = {
    "Adrenal_Gland": "#C7DE7A", "Gallbladder": "#B98B5E", "Heart": "#8E7CC3",
    "Liver": "#7FB68C", "Lung": "#7FC0D8", "Muscle": "#4E6BA8",
    "Pancreas": "#C98B4B", "Skin": "#4A7FB5", "Whole_Blood": "#C77FA8",
}
TISSUE_LABEL = {
    "Adrenal_Gland": "Adrenal\nGland", "Gallbladder": "Gallbladder",
    "Heart": "Heart", "Liver": "Liver", "Lung": "Lung", "Muscle": "Muscle",
    "Pancreas": "Pancreas", "Skin": "Skin", "Whole_Blood": "Whole\nBlood",
}

DOT_R = 0.070        # pathway dot radius, uniform for every pathway
DOT_GAP = 0.085      # minimum clearance between dots
RING_PAD = 0.100     # base clearance around the dots
COUNT_PAD = 0.175    # extra clearance per log(pathway count)


def seat(n, radius_seed=0):
    """Phyllotaxis packing of n dots inside a unit disc."""
    gold = math.pi * (3 - math.sqrt(5))
    return np.array([(math.sqrt((i + 0.5) / n) * 0.94 * math.cos(i * gold),
                      math.sqrt((i + 0.5) / n) * 0.94 * math.sin(i * gold))
                     for i in range(n)])


def main():
    nodes = pd.read_csv(IN / "right_panel_network_nodes.csv")
    links = pd.read_csv(IN / "pathway_tissue_links.csv")

    mods = sorted(nodes.module.unique(),
                  key=lambda m: -int((nodes.module == m).sum()))
    tissues = ["Adrenal_Gland", "Gallbladder", "Heart", "Liver", "Lung",
               "Muscle", "Pancreas", "Skin", "Whole_Blood"]

    # ---- dot positions inside each module (unit disc), ring radius ----
    local, ring_r = {}, {}
    for m in mods:
        ids = list(nodes.loc[nodes.module == m, "pathway"])
        n = len(ids)
        xy = seat(n)
        # scale so that neighbouring dots keep DOT_GAP clearance
        for _ in range(60):
            d = np.linalg.norm(xy[:, None, :] - xy[None, :, :], axis=2)
            np.fill_diagonal(d, np.inf)
            if d.min() >= 2 * DOT_R + DOT_GAP:
                break
            xy *= 1.05
        for i, p in enumerate(ids):
            local[p] = xy[i]
        # ring radius = tight enclosing radius + a small count-dependent pad,
        # so the circle grows slightly with the number of pathways it holds
        tight = float(np.linalg.norm(xy, axis=1).max() + DOT_R)
        ring_r[m] = tight + RING_PAD + COUNT_PAD * math.log1p(n)

    # ---- module centres on two rows ----
    GAP = 0.62
    rows = [mods[:6], mods[6:]]
    cx, cy = {}, {}
    y_top_cursor = 0.0
    row_centres = []
    for row in rows:
        tallest = max(ring_r[m] for m in row)
        row_y = y_top_cursor - tallest
        row_centres.append(row_y)
        tw = sum(2 * ring_r[m] for m in row) + GAP * (len(row) - 1)
        cur = 0.0
        for m in row:
            cx[m] = cur + ring_r[m]
            cy[m] = row_y
            cur += 2 * ring_r[m] + GAP
        y_top_cursor = row_y - tallest - GAP - 0.35

    W = max(sum(2 * ring_r[m] for m in row) + GAP * (len(row) - 1)
            for row in rows)
    for row in rows:
        tw = sum(2 * ring_r[m] for m in row) + GAP * (len(row) - 1)
        off = (W - tw) / 2
        for m in row:
            cx[m] += off

    top_y = row_centres[0] + max(ring_r[m] for m in rows[0])
    bottom_mod_y = row_centres[-1] - max(ring_r[m] for m in rows[-1])
    tissue_y = bottom_mod_y - 2.05

    node_xy = {p: (cx[m] + local[p][0], cy[m] + local[p][1])
               for m in mods
               for p in nodes.loc[nodes.module == m, "pathway"]}

    fig, ax = plt.subplots(figsize=(max(13.5, W * 0.60), 11.5))

    # ---- pathway -> tissue edges (the only edges) ----
    tx = {t: 1.1 + i * (W - 2.2) / (len(tissues) - 1) for i, t in enumerate(tissues)}
    mod_of = nodes.set_index("pathway").module.to_dict()
    segs = []
    for _, r in links.iterrows():
        a = node_xy.get(r.pathway)
        b = tx.get(r.context)
        if a is None or b is None:
            continue
        # Edge runs from the pathway's OWN dot to the tissue. This is the
        # requested semantics: tissue connects to each pathway, not to the
        # module as a whole.
        segs.append(np.array([a, (b, tissue_y + 0.14)]))
    ax.add_collection(LineCollection(segs, colors=[(0.60, 0.60, 0.60, 0.16)],
                                     linewidths=0.22, zorder=3))

    # ---- module rings (colour only here) ----
    for m in mods:
        ax.add_patch(mpatches.Circle((cx[m], cy[m]), ring_r[m],
                                     facecolor=MODULE_COLOR[m], alpha=0.10,
                                     edgecolor=MODULE_COLOR[m], linewidth=1.8,
                                     zorder=2))
        ax.text(cx[m], cy[m] + ring_r[m] + 0.16, MODULE_LABEL[m],
                ha="center", va="bottom", fontsize=8.6, color="#1F1F1F",
                linespacing=0.93, zorder=6)

    # ---- pathway dots: uniform grey, no size variation ----
    for p, (x, y) in node_xy.items():
        ax.add_patch(mpatches.Circle((x, y), DOT_R, facecolor="#D5D5D5",
                                     edgecolor="#6E6E6E", linewidth=0.40,
                                     zorder=6))

    # ---- tissues ----
    for t in tissues:
        ax.add_patch(mpatches.Circle((tx[t], tissue_y), 0.155,
                                     facecolor=TISSUE_COLOR[t],
                                     edgecolor="#3A3A3A", linewidth=0.5,
                                     zorder=7))
        ax.text(tx[t], tissue_y - 0.32, TISSUE_LABEL[t], ha="center", va="top",
                fontsize=8.4, color="#222222", linespacing=0.95, zorder=6)

    ax.text(-1.45, (top_y + bottom_mod_y) / 2, "Pathway\nmodules",
            ha="left", va="center", fontsize=10.0, style="italic",
            color="#444444")
    ax.text(-1.45, tissue_y, "Tissues", ha="left", va="center", fontsize=10.0,
            style="italic", color="#444444")

    ax.set_xlim(-1.6, W + 0.45)
    ax.set_ylim(tissue_y - 1.55, top_y + 1.20)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(
        f"Age-gap pathway modules and the tissues where each pathway is significant\n"
        f"{len(nodes)} pathways in {len(mods)} modules; each grey dot is one "
        f"pathway, edges join a pathway to the tissues where it reaches "
        f"BH-FDR < 0.05", fontsize=10.2, pad=14)

    for e in ("pdf", "png"):
        fig.savefig(FIG / f"Supplementary_Figure_21_age_gap_noBatch.{e}",
                    dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"modules {len(mods)}, pathways {len(nodes)}, "
          f"pathway-tissue edges {len(segs)}")


if __name__ == "__main__":
    main()
