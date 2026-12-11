# Figure Data

Input tables and plotting scripts for the five main figures in the manuscript. See [FIGURES.md](FIGURES.md) for what each figure and panel shows.

## Layout

```
figure_data/
├── Figure_1/                 # main figures
├── Figure_2/
├── Figure_3/
├── Figure_4/
└── Figure_5/
```

Each figure directory follows the same layout:

```
<figure>/
├── input/               # the data tables the panels are drawn from
│   └── shared/          # helper functions shared by the scripts of this figure
└── scripts/             # the plotting code
```

Only the five main figures are included in this release; the extended-data and supplementary figures are not part of this repository.

## Running a figure script

Run the scripts from inside their figure directory. Each script reads the tables in `input/` and draws the corresponding panel. The file names of the inputs match the panel names, so a panel can be traced back to its input table and script directly.
