# GTOP: Phase 1 Somatic

GTOP (Genotype Tissues-Plasma Omics Project) is a long-read multi-omics resource built on paired tissue and plasma samples from a Chinese donor cohort. This repository contains the code and the figure inputs for the Phase 1 somatic analyses: genome assembly and assessment, variant and copy-number calling, annotation and scoring of somatic variants, selection inference, mitochondrial SNV calling and somatic-age modelling.

## Repository layout

```
GTOP-Phase1-Somatic/
├── analysis_pipeline/     # somatic analysis workflows
├── figure_data/           # input tables and plotting scripts
├── LICENSE
└── README.md
```

## Code

Codes for data processing and downstream analyses are available in the [analysis_pipeline/](analysis_pipeline/) directory. Each workflow directory holds one entry script and the helper scripts it calls; the inputs and outputs of every workflow are described in [analysis_pipeline/README.md](analysis_pipeline/README.md).

## Figure data

Input tables and plotting scripts for the main, extended and supplementary figures are available in the [figure_data/](figure_data/) directory. The layout of each figure directory is described in [figure_data/README.md](figure_data/README.md), and the content of every panel is listed in [figure_data/FIGURES.md](figure_data/FIGURES.md).

## Large files

One input table (about 60 MB) is stored with [Git LFS](https://git-lfs.com). Install Git LFS before cloning; without it that file is checked out as a pointer file rather than as data.

```bash
git lfs install
git clone https://github.com/GTOP-Network/GTOP-Phase1-Somatic.git
```

## Data access

Processed data and the GTOP data portal are described in the [GTOP repository](https://github.com/GTOP-Network/GTOP). If you have trouble accessing these data, please contact us to explore other options.

## Citing GTOP

If you use GTOP data or code in your own work, please cite the GTOP manuscript listed in the [GTOP repository](https://github.com/GTOP-Network/GTOP).

## License

This project is covered under the MIT License. See [LICENSE](LICENSE).
