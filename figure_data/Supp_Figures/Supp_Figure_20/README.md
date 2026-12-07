# Supplementary Figure 25

## Contents

- `Supp_Figure_25ab.pdf` — donor permutation test, two panels with a shared
  legend: donors with the same sign (%) and mean range of gap z scores; each
  panel shows the observed statistic vs the permutation mean against the null
  distribution (1,000 within-tissue donor permutations) with one-sided
  empirical P values.
- `Supp_Figure_25c.pdf` — adjusted intra-individual SD of RMSE-standardized
  age gaps vs age (HC3-robust inference, `P = 0.0267`).
- `Supp_Figure_25d.pdf` — 15-donor moving-window inter-individual SD with
  pointwise 95% bootstrap ribbons.

Updated 2026-11-23 from the source package (keys `09_Sul25ab`, `11_Sul25c`,
`12_Sul25d`). The previous 25a/25b deliverables are archived in
`old_20261123_104515/`.

## One-command reproduction

```bash
Rscript scripts/Supp_Figure_25ab.R
Rscript scripts/Supp_Figure_25c.R
Rscript scripts/Supp_Figure_25d.R
```

Each script resolves its own directory and can be run from any working
directory. Required R packages: `data.table`, `ggplot2`, `sandwich`
(`25ab` uses base graphics only).

## Inputs

- `input/Sul25_permutation/` — `summary.csv` and 1,000-row
  `null_distribution.csv` used by `Supp_Figure_25ab.R`.
- `input/11_Sul25c/` — `analysis_donors.csv` (63 donors) plus OOF predictions
  and the raw feature matrix.
- `input/12_Sul25d/` — `rolling_input.csv` and `donor_median_vaf_age.csv`.

Captions are written next to the figures as `FigS4a_caption.md` (25c) and
`FigS4d_caption.md` (25d). Freshly rendered PDFs are pixel-identical to the
source package `figures/` PDFs at 100 dpi.
