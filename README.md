# Mutation Calling Pipeline

## Overview

This pipeline is designed for RNA and DNA mutation analysis, including read preprocessing, alignment, mutation detection, annotation, and downstream filtering of variants detected in healthy or background samples.

For RNA-seq data, the mapping strategy depends on the library construction method. If the RNA library contains UMI information, zUMIs is used because it supports barcode and UMI extraction during read processing, mapping, and quantification. If the RNA library does not contain UMIs, reads are first trimmed with cutadapt and then aligned to the reference genome using STAR.

For DNA-seq data, paired-end reads are aligned to the reference genome using BWA-MEM. The resulting BAM files are then used for DNA mutation detection.

In the mutation detection stage, RNA variants are detected using VarRNA, while DNA variants are detected using GATK Mutect2. For DNA samples with matched healthy or normal controls, Mutect2 should be run in tumor-normal mode. For DNA samples without matched normal controls, Mutect2 can be run in tumor-only mode, preferably together with germline and population resources such as gnomAD to reduce germline contamination.

After variant calling, variants detected in healthy or background samples can be removed from DNA and RNA mutation results as an additional downstream filtering step. This step helps retain candidate disease- or tumor-specific mutations.

For downstream candidate mutation filtering, variants present in healthy/background samples are removed, and variants with gnomAD `AF_raw >= 0.1%` are excluded to reduce recurrent population germline variants. 

## Install

The RNA UMI-based mapping and RNA mutation detection steps require the following external pipelines:

- zUMIs: [https://github.com/sdparekh/zumis](https://github.com/sdparekh/zumis)
- VarRNA: [https://github.com/nch-cloud/VarRNA/tree/main](https://github.com/nch-cloud/VarRNA/tree/main)

Please follow the official installation instructions from each GitHub repository before running the corresponding steps in this pipeline.

## Pipeline Files

```text
1_zUMI config.yaml
2_RNA_Trimming.py
3_RNA_STAR.py
4_DNA_bwa.sh
5_RNA_Varrna_sample.csv
6_RNA_Varrna config.yaml
7_DNA_gatk.sh
8_DNA_remove_health_mutation.sh
9_RNA_remove_health_mutation.py
```

## RNA Analysis Workflow

### 1. UMI-containing RNA libraries

For RNA libraries containing UMIs, use the zUMI configuration file:

```text
1_zUMI config.yaml
```

This configuration is used for Smart-seq3 or other UMI-containing RNA-seq libraries. It defines read structure, barcode and UMI positions, STAR reference files, filtering thresholds, and counting options.

Before running, update the input FASTQ paths, barcode whitelist, STAR index, GTF file, output directory, and zUMIs installation path.

Example command:

```bash
zUMIs.sh -c -y "1_zUMI config.yaml"
```

### 2. Non-UMI RNA libraries

For RNA libraries without UMIs, use the trimming and STAR alignment scripts:

```text
2_RNA_Trimming.py
3_RNA_STAR.py
```

The trimming script uses cutadapt to remove adapters, low-quality bases, short reads, and Read 2 artifacts. The STAR script then performs two-pass RNA alignment and produces sorted BAM files and gene count output.

Run:

```bash
python 2_RNA_Trimming.py
python 3_RNA_STAR.py
```

## DNA Alignment Workflow

DNA paired-end reads are aligned using BWA-MEM:

```text
4_DNA_bwa.sh
```

This script aligns FASTQ files to the reference genome, sorts the BAM files, and creates BAM index files.

Expected input FASTQ pattern:

```text
*_R1.fastq.gz
*_R2.fastq.gz
```

Main output:

```text
<sample>.bam
<sample>.bam.bai
```

Run:

```bash
bash 4_DNA_bwa.sh
```

## RNA Mutation Detection

RNA mutation detection is performed using VarRNA with the following files:

```text
5_RNA_Varrna_sample.csv
6_RNA_Varrna config.yaml
```

The sample CSV file should contain sample names, BAM file paths, and sex information:

```csv
sample,file_path,sex
Sample1,/path/to/Sample1.bam,F
Sample2,/path/to/Sample2.bam,M
```

The VarRNA configuration file defines output paths, software dependencies, reference files, annotation resources, machine learning models, GATK parameters, filtering thresholds, and query output fields.


Run:

```bash
snakemake -p \
    --cluster "qsub -pe smp {threads} -cwd -o qsub_logfiles -e qsub_logfiles" \
    --jobname "sm_{rule}_{wildcards.sample}_{jobid}" \
    --jobs 64 \
    --rerun-incomplete \
    --latency-wait 60
```

After VarRNA mutation detection, RNA candidate mutations can be further filtered using:

```text
9_RNA_remove_health_mutation.py
```

This script removes variants present in healthy/background RNA samples and excludes variants with gnomAD `AF_raw >= 0.1%`.

Main RNA output files:

```text
somatic_rna_all.csv
driver_mutations_rna.csv
```

## DNA Mutation Detection

DNA mutation detection is performed using GATK Mutect2:

```text
7_DNA_gatk.sh
```

The script includes the following major steps:

1. Mark duplicates
2. Base quality score recalibration
3. Apply BQSR
4. Mutect2 variant calling
5. Learn read orientation model
6. Get pileup summaries
7. Calculate contamination
8. Filter Mutect2 calls
9. Normalize VCF files with bcftools
10. Annotate PASS variants with ANNOVAR

Run:

```bash
bash 7_DNA_gatk.sh
```

## Healthy or Background Variant Removal

Variants detected in healthy or background samples can be removed after variant calling.

For DNA results, this is performed by:

```text
8_DNA_remove_health_mutation.sh
```

For RNA results, this is performed by:

```text
9_RNA_remove_health_mutation.py
```

The scripts identify healthy/background samples using the `H_` or `H` prefix, depending on the corresponding DNA or RNA script.

The DNA script extracts PASS variants from healthy samples, merges them into a healthy background variant set, and subtracts this set from cancer or disease samples. Remaining variants are annotated with ANNOVAR, filtered by gnomAD `AF_raw < 0.1%`, and merged into a final table.

The RNA script builds a healthy/background RNA variant set from VarRNA prediction outputs, removes these variants from cancer or disease samples, and then keeps variants with gnomAD `AF_raw < 0.1%` or missing `AF_raw` annotation.

Final DNA output files:

```text
all_samples.DNA_PASS_somatic.counts.tsv
all_samples.DNA_PASS_somatic.hg38_multianno.txt
```

Final RNA output files:

```text
somatic_rna_all.csv
driver_mutations_rna.csv
```

## Notes

Before running the pipeline, all placeholder paths must be replaced with real paths in your computing environment.

Please check the following items carefully:

- The reference genome build should be consistent across all steps.
- FASTQ file names should match the expected naming patterns.
- BAM sample names should match the sample names used in downstream scripts.
- Downstream DNA and RNA candidate mutation filtering uses gnomAD `AF_raw < 0.1%`
- VCF files should be indexed before downstream comparison.
- ANNOVAR database versions should match the selected genome build.

This README is a starting template and can be edited according to the final experimental design, sample information, and computing environment.