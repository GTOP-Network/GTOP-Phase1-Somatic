# Extended Figure 3

Mitochondrial DNA coverage, copy number and somatic variation across human tissues.

## One-command reproduction

```bash
python3 scripts/Extended_Figure_3.py
```

The script resolves its own directory, so it can be run from any working
directory:

```bash
python3 /media/london_A/limingshi/somatic/figure_data/Ext_fig/Extended_Figure3/scripts/Extended_Figure_3.py
```

Output goes to `render/` as PDF, PNG and SVG at 180 x 200 mm; the delivered PDF
in this folder is a copy of `render/mtDNA_five_panels_357.180x200mm.pdf`.

Required: Python 3 with `pandas`, `numpy` and `matplotlib`. The study typeface is
Arial; where Arial is unavailable the script falls back to Liberation Sans, which
is metric-compatible and is what the delivered PDF embeds.

## Figure encoding

- **a** mtDNA mean coverage along chrM per tissue, with the D-loop, protein
  coding, rRNA and tRNA regions and the blacklisted regions annotated beneath.
- **b** mtDNA copy number per sample, grouped by tissue.
- **c** Density of variant allele fraction.
- **d** SBS6 substitution spectrum.
- **e** Functional consequence of the called variants.

## Input

`input/mtDNA_plot_data.357.tsv.gz` is a single long-format table; each
`record_type` uses its own columns:

- `coverage` — `Tissue, POS, mean_coverage, samples` (30 tissues x 16,569 sites).
- `copy_number` — `sample, Tissue, mtDNA_CN` (353 samples).
- `snv` — `sample, Tissue, CHROM, POS, REF, ALT, Mutect2_AF, SBS6,
  functional_category` (907 sample-SNV pairs, 357 distinct SNVs).
- `gene` — `POS, end, region`; `blacklist` — `POS`;
  `tissue_color` — `Tissue, color`;
  `vaf_density` — `VAF_percent, density_per_log10_VAF`.

The script asserts these counts and raises instead of plotting a table that does
not match the study callset.

## Provenance

Somatic mtSNVs were called with the pipeline kept in
`figure_data/analysis_pipeline/mtSNV_calling/` (GATK Mutect2 plus Mutserve,
NUMT-site and contamination filtering, tissue-sharing selection). The study
callset comprised 907 records and 357 distinct SNVs.

## Version history

- `2026-12-03` — script updated by the source: panel c x-axis label changed from
  `VAF (%)` to `Heteroplasmy (%)`. Tablet re-rendered; data and all five panels
  otherwise unchanged. Previous script archived in `old_20261203_175104/`.


- `old_406snv_20261130_110826/` — the previous 406-SNV rendering: script, input
  table and PDF before the callset was re-derived.
- `old/` — the October R-based version.
