# Mitochondrial somatic SNV calling

Use a tab-separated manifest in the following column order, with one row per input BAM, including samples with zero calls.

```tsv
sample	donor	tissue	haplocheck_qc	bam
sample_A	donor_1	Liver	PASS	data/sample_A.bam
sample_B	donor_1	Blood	PASS	data/sample_B.bam
```

**Tools and references.** Set `GATK_CALL` and `GATK_FILTER` to the GATK 4.1.8.1 and 4.1.7.0 launchers (Java 8), `MUTSERVE_JAR` to the Mutserve 2.0.3 JAR, and `JAVA` to its Java executable (Java 15 in the study). The scripts also use samtools ≥1.22, bcftools with atomization support, BWA 0.7.17, Python 3.11 with pandas and NumPy, and R. Set `MT_REF`, `SHIFT_REF` and `SHIFT_CHAIN` to the Broad GRCh38 standard chrM FASTA, its 8,000-bp-shifted FASTA and `ShiftBack.chain`. Use indexed FASTAs with sequence dictionaries and BWA indexes. Set `MUTSERVE_REF` to the indexed standard sequence with the FASTA header `>chrM`. [Broad reference inputs](https://github.com/broadinstitute/gatk/blob/4.1.8.1/scripts/mitochondria_m2_wdl/ExampleInputsMitochondriaPipeline.json)

**Site filters.** The seven chrM intervals in `somatic.py` use 1-based inclusive coordinates. All alternate alleles at the 381 distinct chrM positions in the mitoclock NUMT table are excluded. Download and verify the study version once. Set `NUMT_SITES` to use a different local path to the same file. [Published method](https://doi.org/10.1038/s43587-025-00890-6) · [Versioned site list](https://github.com/xlilab/mitoclock/blob/61eab48a13c58d2149ed58dcd5c43ccc4c8353b2/06_example_input/NUMT_FP.txt)

```bash
export NUMT_SITES="${NUMT_SITES:-$HOME/.cache/mtSNV/NUMT_FP.txt}"
mkdir -p "$(dirname "$NUMT_SITES")"
curl -fL --retry 3 -o "$NUMT_SITES" \
  https://raw.githubusercontent.com/xlilab/mitoclock/61eab48a13c58d2149ed58dcd5c43ccc4c8353b2/06_example_input/NUMT_FP.txt &&
  printf '%s  %s\n' '22e0b9ceb67c8993092caeab9999dac13cab05e76d5403e506af5850ba37ea40' "$NUMT_SITES" | sha256sum -c -
```

**Study inputs.** The manifest comprised 353 samples. Supply coordinate-sorted, indexed GRCh38 WGS BAMs with read groups and record the Haplocheck status of each sample in the manifest (`NO` → `PASS`, `YES` → `FAIL`, undetermined → `UNKNOWN`). The pipeline aligns mitochondrial reads to the standard and shifted references for Mutect2. If the original WGS BAMs for Mutserve are supplied separately, set `MUTSERVE_WGS_DIR` to the directory containing `<sample>.bam`.

From `02_Variant_calling/`, run:

```bash
bash mtSNV_calling.sh samples.tsv results
```

**Selection and output.** Only Haplocheck-PASS samples contribute to tissue sharing. Donors must have at least two remaining tissue types. All such tissues count toward the donor’s total, including those with zero calls. An SNV supported by both callers in every remaining tissue is excluded. This comparison uses the full positive PASS calls from both callers before applying the VAF and read-count thresholds. Retained putative somatic SNVs must pass site QC and have 0.005 < VAF < 0.95 and ≥3 alternate reads in each caller. The output is `results/cohort/somatic.final.tsv.gz`, one row per retained sample–SNV. The study callset comprised 903 records and 357 distinct SNVs.

