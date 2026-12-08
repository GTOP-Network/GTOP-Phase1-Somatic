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
