# Figure Data

Input tables and plotting scripts for the five main figures in the manuscript.

## Layout

```
figure_data/
├── Figure_1/
├── Figure_2/
├── Figure_3/
├── Figure_4/
└── Figure_5/
```

Each figure directory follows the same layout:

```
<figure>/
├── input/               # the data tables the panels are drawn from
├── scripts/             # the plotting code
└── shared/              # helper functions shared by the scripts of this figure
```

Scripts that are called by another script rather than run directly are kept in `scripts/helpers/`.

Only the five main figures are included in this release; the extended-data and supplementary figures are not part of this repository.

## Running a figure script

Run the entry scripts from inside `scripts/`. Each script reads the tables in `input/` and draws the corresponding panel. The file names of the inputs match the panel names, so a panel can be traced back to its input table and script directly.
