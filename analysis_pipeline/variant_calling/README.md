# Variant Calling Tools

Reference: https://github.com/GTOP-Network/GTOP/tree/main/analysis_pipeline

## Directory Structure

```
variant_calling/
├── single-sample/
│   ├── run_clairsto.sh
│   ├── run_deepsomatic.sh
│   ├── run_mutect2.sh
│   └── run_mosaicforecast.sh
├── paired-sample/
│   ├── run_deepsomatic_paired.sh
│   ├── run_mutect2_paired.sh
│   └── run_strelka2.sh
├── filter_variants.py
└── README.md
```

## Single-Sample Mode

### Mutect2

```bash
TUMOR_BAM="/path/to/tumor.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
PON_VCF="/path/to/pon.vcf.gz"
GERMLINE_RESOURCE="/path/to/af-only-gnomad.hg38.vcf.gz"
GATK_BIN="/path/to/gatk"

bash single-sample/run_mutect2.sh
```

### DeepSomatic

```bash
TUMOR_BAM="/path/to/tumor.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
SIF_PATH="/path/to/deepsomatic.sif"

bash single-sample/run_deepsomatic.sh
```

### ClairsTO

```bash
TUMOR_BAM="/path/to/tumor.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
CLAIRS_TO="/path/to/ClairS-TO/run_clairs_to"

bash single-sample/run_clairsto.sh
```

### MosaicForecast

```bash
INPUT_VCF="/path/to/input.vcf.gz"
TUMOR_BAM="/path/to/tumor.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
UMAP_BW="/path/to/k24.umap.wg.bw"
MF_DIR="/path/to/MosaicForecast"

bash single-sample/run_mosaicforecast.sh
```

## Paired-Sample Mode

### Mutect2

```bash
TUMOR_BAM="/path/to/tumor.bam"
NORMAL_BAM="/path/to/normal.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
PON_VCF="/path/to/pon.vcf.gz"
GERMLINE_RESOURCE="/path/to/af-only-gnomad.hg38.vcf.gz"
GATK_BIN="/path/to/gatk"

bash paired-sample/run_mutect2_paired.sh
```

### DeepSomatic

```bash
TUMOR_BAM="/path/to/tumor.bam"
NORMAL_BAM="/path/to/normal.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
SIF_PATH="/path/to/deepsomatic.sif"

bash paired-sample/run_deepsomatic_paired.sh
```

### Strelka2

```bash
TUMOR_BAM="/path/to/tumor.bam"
NORMAL_BAM="/path/to/normal.bam"
OUTPUT_DIR="/path/to/output"
REF_FASTA="/path/to/hg38.fasta"
STRELKA_BIN="/path/to/strelka/bin/configureStrelkaSomaticWorkflow.py"

bash paired-sample/run_strelka2.sh
```

## Input Requirements

**BAM files:**
- Sorted and indexed (.bai)
- Read group information included

**Reference genome:**
- FASTA format with index (.fai, .dict)

**Panel of Normals:**
- Compressed VCF with index (.vcf.gz, .tbi)

## Output

Standard VCF format:
- `{sample}.vcf.gz`
- `{sample}.filtered.vcf.gz` (Mutect2)
- `{sample}.g.vcf.gz` (DeepSomatic)

## Somatic variant filtering

The single-sample candidate set requires support from at least two of Mutect2, DeepSomatic and ClairS-TO and passes MosaicForecast. The paired-sample candidate set requires support from at least two of Mutect2, DeepSomatic and Strelka2.

The filtering functions in filter_variants.py correspond to the 16 exclusion criteria in Supplementary Methods 4.1. Use consensus_candidates for the caller-supported candidates, then apply filter_variants to each sample's calls. Apply remove_recurrent to donor records using their GRCh38 keys when available. Multiple tissues from one donor count once; variants without a GRCh38 key are retained.

| Step | Exclusion criterion |
| --- | --- |
| 1 | Non-chromosomal contigs, including mitochondrial sequence |
| 2 | Variants whose REF and ALT become identical after projection to GRCh38 (CrossMap Fail(REF==ALT)); unmapped variants are retained |
| 3 | gnomAD v4.1 population allele frequency greater than 0.01% |
| 4 | VAF greater than 0.35 |
| 5 | Two or more variants within 1 kb |
| 6 | Segmental duplications |
| 7 | Telomeres or centromeres |
| 8 | Two or fewer alternative reads |
| 9 | Alternative reads from only one strand |
| 10 | Site coverage outside sample mean depth ±3 standard deviations |
| 11 | More than half of alternative-supporting reads clipped |
| 12 | Indel length greater than 20 bp |
| 13 | Indels in homopolymer tracts with more than three repeat units or RepeatMasker regions |
| 14 | Mean mapping quality or base quality of alternative-supporting reads below 25 |
| 15 | Misassembled regions for DSA-based analysis |
| 16 | Variants observed in at least two donors across any tissue type |

Supply ref_alt_failures as the source variant keys reported by CrossMap as Fail(REF==ALT). Supply gnomad_af as source-coordinate variant keys mapped to gnomAD v4.1 allele frequencies; values greater than 0.0001 are removed. Supply VAF and depth as mappings keyed by key(record). Pass the chromosome-contig allowlist in chromosomes; mitochondrial contig names are excluded. Load the region annotations with load_bed. The BAM provides alternative-read count, read strand, clipping, base quality and mapping quality.

key(record) is (contig, position, REF, ALT). cohort maps each donor ID to (GRCh38 key or None, VCF record) pairs.
