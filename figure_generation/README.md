# Figure Generation

Code that reproduces the manuscript figures from the somatic analysis outputs.

Each figure directory contains the plotting scripts for one panel group, a short README describing inputs and outputs, and no data. Inputs are read from the analysis output directories described in [../analysis_pipeline/README.md](../analysis_pipeline/README.md).

```
figure_generation/
├── Figure_1/            # cohort and tissue overview
├── Figure_2/            # somatic burden and variant classes
├── Figure_3/            # clonal architecture
├── Figure_4/            # mutational signatures
├── Figure_5/            # somatic xQTL
├── Extended_Figures/
├── Supp_Figures/
└── README.md
```

> **Status: scaffold.** Directories are placeholders; plotting scripts are added together with the corresponding analysis stage.

## Running a figure script

```bash
cd figure_generation/Figure_1
Rscript plot_figure1.R --config ../../figure_generation/config.example.yml
```

Figure scripts must not recompute analyses. If a figure needs a derived quantity, that quantity belongs in the corresponding analysis stage.
