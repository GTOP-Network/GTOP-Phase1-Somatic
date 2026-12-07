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
│   ├── Extended_Figure_1/
│   ├── Extended_Figure_2/
│   ├── Extended_Figure_3/
│   ├── Extended_Figure_3_cosine_similarity/
│   ├── Extended_Figure_4/
│   ├── Extended_Figure_5/
│   └── Extended_Figure_6_method_overlap_burden/
└── Supp_Figures/             # Supp_Figure_1 ... Supp_Figure_23
```

Each figure directory follows the same layout:

```
<figure>/
├── input/               # the data tables the panels are drawn from
├── scripts/             # the plotting code
└── prepare/             # optional, code that prepares the input tables
```

## Running a figure script

Run the scripts from inside their figure directory. Each script reads the tables in `input/` and draws the corresponding panel. The file names of the inputs match the panel names, so a panel can be traced back to its input table and script directly.

## Large files

All input tables are small enough to be stored directly in the repository; Git LFS is no longer used.
