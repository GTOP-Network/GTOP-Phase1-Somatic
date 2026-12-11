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
│   └── shared/          # helper functions shared by the scripts of this figure
└── scripts/             # the plotting code
```

## Supplementary figures

`Supp_Figures/` holds one directory per supplementary figure, numbered `Supp_Figure_N` as in the supplementary legends.

## Running a figure script

Run the scripts from inside their figure directory. Each script reads the tables in `input/` and draws the corresponding panel. The file names of the inputs match the panel names, so a panel can be traced back to its input table and script directly.
