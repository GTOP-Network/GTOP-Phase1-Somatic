# Figure Data

Input tables, plotting scripts and rendered panels for the figures in the manuscript.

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
├── Supp_Figures/             # Supp_Figure_1 ... Supp_Figure_23
├── mtDNA_figure_GitHub.zip
├── mtSNV_calling_GitHub.zip
└── path
```

Each figure directory follows the same layout:

```
<figure>/
├── input/               # the data tables the panels are drawn from
├── scripts/             # the plotting code
├── render/              # optional, vector and raster exports of multi-panel figures
└── <panel>.pdf          # the rendered panel
```

## Running a figure script

Run the scripts from inside their figure directory. Each script reads the tables in `input/` and writes its panel next to the scripts or into `render/`. The file names of the inputs match the panel names, so a panel can be traced back to its input table and script directly.

The two archives bundle the complete input data and plotting code for the mitochondrial figure and the mitochondrial SNV calling figure.

## Large files

`Supp_Figures/Supp_Figure_19/input/06_Sul24a_b/keep_tissue_shared/permutation/per_tissue_permutation_values.csv` is stored with Git LFS because of its size. Run `git lfs install` before cloning or pulling, otherwise the file is a pointer rather than data.
