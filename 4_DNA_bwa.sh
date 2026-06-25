#!/bin/bash

REF=""           # path to the reference gene
DATA=""          # path to your data          
OUT=""            # Path to the output
SAMTOOLS=""       # Path to the samtools 

mkdir -p $OUT

for R1 in $DATA/*_R1.fastq.gz; do
    SAMPLE=$(basename $R1 _R1.fastq.gz)
    R2=${R1/_R1.fastq.gz/_R2.fastq.gz}

    echo "Processing $SAMPLE..."
# -M Mark the shorter split hits as secondary alignment
# -t How many threads you use depend on the server
# SAMTOOLS sort Sorted by the genomic coordinate
    bwa mem \
        -M \
        -t 28 \
        -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA\tLB:lib1" \
        $REF \
        $R1 $R2 | \
    $SAMTOOLS sort -@ 28 -o $OUT/${SAMPLE}.bam       

    $SAMTOOLS index $OUT/${SAMPLE}.bam      

    echo "$SAMPLE done!"
done

echo "All samples done!"
