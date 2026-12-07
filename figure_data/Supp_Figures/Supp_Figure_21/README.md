# Supplementary Figure 22

## One-command reproduction

```bash
Rscript scripts/Supp_Figure_22.R
```

The script resolves its own directory, so it can be run from any working
directory:

```bash
Rscript /media/london_A/limingshi/somatic/figure_data/supp_fig/Figure4_related_Supp_Figure_22/scripts/Supp_Figure_22.R
```

Required R packages: `data.table`, `ggplot2`, `ggforce`, `shadowtext` and
`grid`.

## Layout

Network panel only, on a 286 x 220 pt page - two thirds of the earlier 430 x 330
pt, with the font sizes, legend box and every millimetre-based gap scaled by the
same factor, so the figure is a true 2/3 reduction rather than a reflow. The
tissue-coverage bar chart that used to sit on the left is gone; earlier versions
are kept in `old_20261125_181330/` (two-panel) and `old_20261125_200133/`
(network-only at full size).

Inside each cluster the circles are pulled towards the module centroid by
`TIGHTEN = 0.55`, which closes the wide invisible moat the layout radius used to
leave between discs. The factor is backed off automatically if the drawn discs
would touch, and the script asserts that no two circles overlap.

- after the cluster tightening the packing is rotated 70 degrees
  counter-clockwise about its own centroid;
- the four clusters along the bottom edge - Transcription and gene regulation,
  Development and ECM, Translation and protein homeostasis and
  Disease-associated - share one baseline, so their names print as a single
  horizontal row;
- every module label stays horizontal; the four bottom labels print directly
  under their clusters and the rest print away from the graph;
- the `-log10 FDR` size legend sits in the upper-left corner the rotation left
  free;
- node diameters keep the calibrated range (0.0096-0.0492 in radius).

## Covariate

Biological age is `chronological age + mean_age_gap`, with the gap taken from the
recomputed mutation clock of 2026-11-22 (`donor_tissue_age_gaps_recomputed.csv`,
293 donor-tissue profiles). The recomputed table uses published pseudonyms while
the RNA matrices use the original donor codes; the two are joined through the
archived anonymous feature matrix that the upstream pipeline asserts
frame-equal.

The full chain was re-run on this covariate: gene-level Spearman per tissue ->
per-tissue fgsea (identical parameters) -> coverage counts and network.

## Figure encoding

- Network: pathway-pathway graph among the 128 pathways significant in at least
  one tissue (906 edges), rotated 70 degrees counter-clockwise.
- Edges: gene-set Jaccard index `>= 0.20`; edge width and darkness encode
  Jaccard similarity.
- Node fill: major functional category.
- Node size: `-log10(FDR)` of the strongest per-tissue evidence, so smaller FDR
  gives a larger circle.

The network layout is deterministic and reproduces identically across R
sessions.

## Directory contents

```text
Figure4_related_Supp_Figure_22/
├── README.md
├── Supplementary_Figure_22.pdf
├── Supplementary_Figure_22.png
├── input/
│   └── 12_Sul22a_b/
│       ├── left_panel_147_major_category.csv   (no longer plotted)
│       ├── right_panel_network_nodes.csv
│       └── right_panel_network_edges.csv
├── reference/
│   └── reference_layout_510x277pt.pdf
├── scripts/
│   └── Supp_Figure_22.R
└── validation_results/
    ├── right_panel_network_nodes_plotted.csv
    └── plot_label_audit.csv
```

## Input files

`input/12_Sul22a_b/` holds the three plotted tables:

- `left_panel_147_major_category.csv`: 147 pathways with tissue coverage and
  major functional category.
- `right_panel_network_nodes.csv`: network nodes with module, category, FDR and
  layout coordinates.
- `right_panel_network_edges.csv`: 906 edges at Jaccard >= 0.20.

The plotting script now reads only the two network CSVs; the coverage table is
retained for provenance.

## Validation

The script writes the plotted node table (pathway, module, FDR, rotated
coordinates and draw radii) to
`validation_results/right_panel_network_nodes_plotted.csv` and the label/legend
geometry to `validation_results/plot_label_audit.csv`. It asserts that no two
circles overlap, that the four bottom clusters share a baseline, that every
module label clears the circles, the other labels and the size legend, and
prints the panel dimensions.

## Data provenance

Per-tissue fgsea over the 147 analyzable Nature 2026 human-aging pathways; a
pathway enters the network at BH-adjusted P < 0.05 in at least one tissue.
Network edges represent shared gene membership, not causal or experimentally
validated regulatory interactions.
