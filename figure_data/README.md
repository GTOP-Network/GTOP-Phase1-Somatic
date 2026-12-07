# Figure Data

Input tables and plotting scripts for the figures in the manuscript. See [FIGURES.md](FIGURES.md) for what each figure and panel shows.

## Layout

```
figure_data/
├── Figure_1/                 # main figures
├── Figure_2/
├── Figure_3/
├── Figure_4/
├── Figure_5/
├── Extended_Figures/
└── Supp_Figures/
```

Each figure directory follows the same layout:

```
<figure>/
├── input/               # the data tables the panels are drawn from
├── scripts/             # the plotting code
├── prepare/             # optional, code that prepares the input tables
└── reference/           # optional, reference renderings used for comparison
```

## Supplementary figures

`Supp_Figures/` contains two naming families. Directories named `Supp_Figure_N` come from the numbered supplementary series; directories named `FigureX_related_Supp_Figure_N` group the supplementary panels that belong with main figure X. Both are kept as delivered so that file names continue to match the source analyses.

## Running a figure script

Run the scripts from inside their figure directory. Each script reads the tables in `input/` and draws the corresponding panel. The file names of the inputs match the panel names, so a panel can be traced back to its input table and script directly.
