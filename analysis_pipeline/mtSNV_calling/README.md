# Mitochondrial SNV Calling

## Directory Structure

```text
mtSNV_calling/
├── prepare_alignments.sh
├── filter_fragments.py
├── run_mutect2.sh
├── run_mutserve.sh
├── filter_variants.py
├── strand_bias.R
└── README.md
```

## Variant Calling

Set the paths in the scripts. Run the following commands in order in a separate directory for each sample.

### Read preparation

Realign mitochondrial reads for Mutect2. For both callers, exclude fragments with discordant read pairs or split reads linking chrM to a nuclear chromosome.

```bash
SCRIPT_DIR=/path/to/mtSNV_calling
bash "$SCRIPT_DIR/prepare_alignments.sh"
python "$SCRIPT_DIR/filter_fragments.py"
```

### Mutect2

```bash
bash "$SCRIPT_DIR/run_mutect2.sh"
```

### Mutserve

```bash
bash "$SCRIPT_DIR/run_mutserve.sh"
```

## Input Requirements

- Coordinate-sorted, indexed GRCh38 WGS BAMs with read group information.
- [Standard and shifted chrM references](https://github.com/broadinstitute/gatk/blob/4.1.8.1/scripts/mitochondria_m2_wdl/ExampleInputsMitochondriaPipeline.json) with FASTA and BWA indexes, sequence dictionaries and the liftover chain.
- A sample table with `sample`, `donor`, `tissue` and `haplocheck_qc`, including samples with zero calls.
- The [published NUMT site list](https://doi.org/10.1038/s43587-025-00890-6).

```bash
curl -fLO https://raw.githubusercontent.com/xlilab/mitoclock/61eab48a13c58d2149ed58dcd5c43ccc4c8353b2/06_example_input/NUMT_FP.txt
```

## Output

- Mutect2 produces `final.vcf.gz` in standard chrM coordinates.
- Mutserve produces `calls.vcf.gz`, `calls.txt` and `calls_raw.txt`.

## Somatic SNV filtering

The functions in `filter_variants.py` implement the criteria in Supplementary Methods 4.6. Tissue sharing is assessed after sample QC and before applying the VAF and read count thresholds.

| Step | Selection criterion |
| --- | --- |
| 1 | PASS in both callers with positive VAF and alternate read support for the same sample and allele |
| 2 | Haplocheck PASS and at least two remaining tissue types per donor |
| 3 | Detected in a subset of the donor's remaining tissue types |
| 4 | 0.5% < VAF < 95% and at least three alternate reads in each caller |
| 5 | MPOS ≥4 bp |
| 6 | Pass the strand bias test for variants with Mutect2 VAF <50% |
| 7 | Outside the seven blacklisted chrM intervals and the 381 NUMT-associated positions |

Supply normalized chrM SNVs as pandas tables keyed by `sample`, `CHROM`, `POS`, `REF` and `ALT`. Preserve the source allele index when splitting multiallelic records and decomposing complex variants with `bcftools norm`.

- **Mutect2** — Supply `FILTER`, allele-specific `AS_FilterStatus`, `Mutect2_AF`, `Mutect2_ALT_AD`, `MPOS` and `strand_pass`. Compute `strand_pass` with `strand_bias.R` using `AS_SB_TABLE` or, for biallelic sites, `SB` as a fallback. Set MPOS and strand counts to missing for SNVs derived from complex alleles.
- **Mutserve** — Supply `Filter` and integer `Type` from the calls table. Use `mutserve_support` to obtain `Mutserve_ALT_AD` and `Mutserve_AF` for each alternate allele from the raw counts and fractions.

```python
import pandas as pd
from filter_variants import consensus_candidates, somatic_candidates, filter_variants

numt_sites = pd.read_csv("NUMT_FP.txt", sep="\t")
consensus = consensus_candidates(mutect2, mutserve)
somatic = somatic_candidates(consensus, samples)
final = filter_variants(somatic, numt_sites)
```

The final table contains one row per retained sample–SNV pair. Mutect2 VAF was used to estimate heteroplasmy.
