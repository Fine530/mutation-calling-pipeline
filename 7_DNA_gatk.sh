#!/bin/bash
set -euo pipefail

# ==============================================================================
# 1. PATH AND RESOURCE CONFIGURATIONS
# ==============================================================================
REF=/path/to/your/GRCh38.p13.genome.fa  # path to the reference file(hg38)
GNOMAD=/path/to/your/af-only-gnomad.hg38.vcf.gz  # path to the gnom_AD reference file
DBSNP=/path/to/your/dbsnp151_common.hg38.vcf.gz # path to the dbsnp reference file
ANNOVAR=/path/to/your/annovar    # path to your annotation file
HUMANDB=/path/to/your/human_db
BUILDVER="hg38"                  # reference file version 
PROTOCOL="refGene,clinvar_20221231,gnomad30_genome,cosmic70,dbnsfp42a"  # functional file 
OPERATION="g,f,f,f,f"  #g = gene-based annotation, f = filter-based annotation


BAM_DIR="/path/to/your/bam_file"   # path to you bam file 
OUT_DIR="/path/to/your/gatk_results"  
TMP_DIR="/path/to/your/tmp"

mkdir -p "$OUT_DIR"
mkdir -p "$TMP_DIR"

# ==============================================================================
# 2. CORE VARIANT CALLING PIPELINE FUNCTION
# ==============================================================================
run_sample() {
    SAMPLE=$1
    OUT=$OUT_DIR/$SAMPLE
    mkdir -p "$OUT"

    echo "========================================================================"
    echo "==== Starting processing for sample: $SAMPLE ===="
    echo "========================================================================"
# -XX:ParallelGCThreads=4 garbage collection use 4 threads, 
# -Xmx32g maximum  use 32 GB
    # Step 1: Mark Duplicates 
    # Just mark the duplicates not delete it, reduce the false positive
    if [ ! -s "$OUT/${SAMPLE}.markdup.bam" ]; then
        echo "--> Running MarkDuplicates for ${SAMPLE}"
        gatk MarkDuplicates \
            --java-options "-Xmx32g -XX:ParallelGCThreads=4 -Djava.io.tmpdir=$TMP_DIR" \
            -I "$BAM_DIR/${SAMPLE}.bam" \
            -O "$OUT/${SAMPLE}.markdup.bam" \
            -M "$OUT/${SAMPLE}.metrics.txt" \
            --CREATE_INDEX true
    else
        echo "--> Skip MarkDuplicates: ${SAMPLE} (Output already exists)"
    fi

    # Step 2: Base Quality Score Recalibration
    # Which sites are known variants and should not be treated as sequencing errors
    if [ ! -s "$OUT/${SAMPLE}.recal.table" ]; then
        echo "--> Running BaseRecalibrator for ${SAMPLE}"
        gatk BaseRecalibrator \
            --java-options "-Xmx32g -XX:ParallelGCThreads=4 -Djava.io.tmpdir=$TMP_DIR" \
            -I "$OUT/${SAMPLE}.markdup.bam" \
            -R "$REF" \
            --known-sites "$DBSNP" \
            -O "$OUT/${SAMPLE}.recal.table"
    else
        echo "--> Skip BaseRecalibrator: ${SAMPLE} (Output already exists)"
    fi

    # Step 3: Apply BQSR to bam file
    if [ ! -s "$OUT/${SAMPLE}.recal.bam" ]; then
        echo "--> Running ApplyBQSR for ${SAMPLE}"
        gatk ApplyBQSR \
            --java-options "-Xmx32g -XX:ParallelGCThreads=4 -Djava.io.tmpdir=$TMP_DIR" \
            -I "$OUT/${SAMPLE}.markdup.bam" \
            -R "$REF" \
            --bqsr-recal-file "$OUT/${SAMPLE}.recal.table" \
            -O "$OUT/${SAMPLE}.recal.bam"
    else
        echo "--> Skip ApplyBQSR: ${SAMPLE} (Output already exists)"
    fi

    # Step 4: Mutect2
    #  --germline-resource "$GNOMAD" which variants are belong to germline mutation
    if [ ! -s "$OUT/${SAMPLE}.unfiltered.vcf.gz" ]; then
        echo "--> Running Mutect2 for ${SAMPLE}"
        gatk Mutect2 \
            --java-options "-Xmx32g -XX:ParallelGCThreads=4 -Djava.io.tmpdir=$TMP_DIR" \
            -R "$REF" \
            -I "$OUT/${SAMPLE}.recal.bam" \
            --germline-resource "$GNOMAD" \
            --f1r2-tar-gz "$OUT/${SAMPLE}.f1r2.tar.gz" \
            --native-pair-hmm-threads 8 \
            -O "$OUT/${SAMPLE}.unfiltered.vcf.gz"
    else
        echo "--> Skip Mutect2: ${SAMPLE} (Output already exists)"
    fi

    # Step 5: Learn Read Orientation Model
    # Usually if it real mutation it will exist in both the forward and reverse chains.
    if [ ! -s "$OUT/${SAMPLE}.orientation.tar.gz" ]; then
        echo "--> Running LearnReadOrientationModel for ${SAMPLE}"
        gatk LearnReadOrientationModel \
            --java-options "-Xmx32g -XX:ParallelGCThreads=4 -Djava.io.tmpdir=$TMP_DIR" \
            -I "$OUT/${SAMPLE}.f1r2.tar.gz" \
            -O "$OUT/${SAMPLE}.orientation.tar.gz"
    else
        echo "--> Skip LearnReadOrientationModel: ${SAMPLE} (Output already exists)"
    fi

    # Step 6: Get Pileup Summaries
    # Collect read pileup information at known population variant sites, usually common SNPs from a resource such as gnomAD
    if [ ! -s "$OUT/${SAMPLE}.pileup.table" ]; then
        echo "--> Running GetPileupSummaries for ${SAMPLE}"
        gatk GetPileupSummaries \
            --java-options "-Xmx32g -XX:ParallelGCThreads=4 -Djava.io.tmpdir=$TMP_DIR" \
            -I "$OUT/${SAMPLE}.recal.bam" \
            -V "$GNOMAD" \
            -L chr1 -L chr2 -L chr3 -L chr4 -L chr5 \
            -L chr6 -L chr7 -L chr8 -L chr9 -L chr10 \
            -L chr11 -L chr12 -L chr13 -L chr14 -L chr15 \
            -L chr16 -L chr17 -L chr18 -L chr19 -L chr20 \
            -L chr21 -L chr22 -L chrX -L chrY \
            -O "$OUT/${SAMPLE}.pileup.table"
    else
        echo "--> Skip GetPileupSummaries: ${SAMPLE} (Output already exists)"
    fi

    # Step 7: Calculate Contamination
    if [ ! -s "$OUT/${SAMPLE}.contamination.table" ]; then
        echo "--> Running CalculateContamination for ${SAMPLE}"
        gatk CalculateContamination \
            --java-options "-Xmx32g -XX:ParallelGCThreads=4 -Djava.io.tmpdir=$TMP_DIR" \
            -I "$OUT/${SAMPLE}.pileup.table" \
            -O "$OUT/${SAMPLE}.contamination.table"
    else
        echo "--> Skip CalculateContamination: ${SAMPLE} (Output already exists)"
    fi

    # Step 8: Filter Mutect2 Calls
    # remove the contamination and orientation flase positive
    if [ ! -s "$OUT/${SAMPLE}.filtered.vcf.gz" ]; then
        echo "--> Running FilterMutectCalls for ${SAMPLE}"
        gatk FilterMutectCalls \
            --java-options "-Xmx32g -XX:ParallelGCThreads=4 -Djava.io.tmpdir=$TMP_DIR" \
            -R "$REF" \
            -V "$OUT/${SAMPLE}.unfiltered.vcf.gz" \
            --ob-priors "$OUT/${SAMPLE}.orientation.tar.gz" \
            --contamination-table "$OUT/${SAMPLE}.contamination.table" \
            -O "$OUT/${SAMPLE}.filtered.vcf.gz"
    else
        echo "--> Skip FilterMutectCalls: ${SAMPLE} (Output already exists)"
    fi

    # Step 9: VCF Normalization
    # Normalize VCF to make variants easier for downstream annotation.
    # -a: atomize complex variants.
    # -m -: split multiallelic variants into separate records.
    # -Oz: output bgzip-compressed VCF.
    if [ ! -s "$OUT/${SAMPLE}.norm.vcf.gz" ]; then
        echo "--> Running bcftools norm for ${SAMPLE}"

        bcftools norm \
            -f "$REF" \
            -a -m - \
            -Oz \
            -o "$OUT/${SAMPLE}.norm.vcf.gz" \
            "$OUT/${SAMPLE}.filtered.vcf.gz"

        tabix -f -p vcf "$OUT/${SAMPLE}.norm.vcf.gz"
    else
        echo "--> Skip bcftools norm: ${SAMPLE} (Output already exists)"
    fi


    # Step 10: ANNOVAR Annotation
    # Extract PASS variants from the normalized VCF and annotate them with ANNOVAR.
    # -nastring .: use "." for missing annotations.
    # -vcfinput: tell ANNOVAR that the input file is in VCF format.
    # -polish: polish VCF-based annotation output.
    if [ ! -s "$OUT/${SAMPLE}.${BUILDVER}_multianno.txt" ]; then
        echo "--> Running ANNOVAR annotation for ${SAMPLE}"

        bcftools view \
            -f PASS \
            -Ov \
            -o "$OUT/${SAMPLE}.pass.vcf" \
            "$OUT/${SAMPLE}.norm.vcf.gz"

        perl "$ANNOVAR/table_annovar.pl" \
            "$OUT/${SAMPLE}.pass.vcf" \
            "$HUMANDB" \
            -buildver "$BUILDVER" \
            -out "$OUT/${SAMPLE}" \
            -remove \
            -protocol "$PROTOCOL" \
            -operation "$OPERATION" \
            -nastring . \
            -vcfinput \
            -polish
    else
        echo "--> Skip ANNOVAR annotation: ${SAMPLE} (Output already exists)"
    fi

    echo "--> Finished execution pipeline for sample: $SAMPLE"
}
# ==============================================================================
# 3. SAMPLE BATCH EXECUTION LOOP
# ==============================================================================

# your own sample name
SAMPLES=(
    
)  

for SAMPLE in "${SAMPLES[@]}"; do
    echo "========================================================================"
    echo "Starting sample: $SAMPLE"
    echo "========================================================================"

    run_sample "$SAMPLE"
done

echo "========================================================================"
echo "All samples completed successfully up to ANNOVAR annotation!"
echo "========================================================================"

