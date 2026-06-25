# 1. Automatically identifies healthy sample directories and cancer sample
#    directories under BASE_DIR.
#
# 2. Applies PASS filtering to the norm.vcf.gz files from all healthy
#    samples, extracts PASS sites, and merges them into one healthy
#    background variant set.
#
# 3. Applies PASS filtering to each cancer sample norm.vcf.gz file to obtain
#    variants that passed GATK filtering.
#
# 4. Removes variants from each cancer sample if the same CHROM, POS, REF
#    and ALT are also present in the healthy background set.
#
# 5. Annotates the remaining candidate somatic variants with ANNOVAR using
#    refGene, ClinVar, gnomAD, dbNSFP and COSMIC databases.
#
# 6. Removes variants with gnomAD AF_raw >= 0.001 after ANNOVAR annotation.
#    Variants with AF_raw "." or empty are retained.
#
# 7. Counts the number of variants before and after healthy-background
#    subtraction and gnomAD AF filtering for each cancer sample.
#
# 8. Merges the filtered ANNOVAR annotation results from all cancer samples
#    into one final table:
#    all_samples.DNA_PASS_somatic.hg38_multianno.txt

# ================================================================
# bcftools -c none   Require an exact match of CHROM, POS, REF and ALT when comparing variants
# bcftools -n~10   Subtract healthy background variants from cancer PASS variants. The pattern "10" means: 1 = present in the first VCF  ($pass_vcf) 0 = absent from the second VCF ($H_UNION)


#!/bin/bash
set -euo pipefail

BASE_DIR="/path/to/your/gatk_results"
ANNOVAR="/path/to/your/annovar"
HUMANDB="/path/to/your/human_db"
THREADS=16

FINAL_TXT="${BASE_DIR}/all_samples.DNA_PASS_somatic.hg38_multianno.txt"
COUNT_TSV="${BASE_DIR}/all_samples.DNA_PASS_somatic.counts.tsv"

TMP_DIR="${BASE_DIR}/.tmp_somatic_$$"
mkdir -p "$TMP_DIR"

cleanup() {
    rm -rf "$TMP_DIR"
}
trap cleanup EXIT

shopt -s nullglob

HEALTHY_DIRS=("${BASE_DIR}"/H_*)
ALL_DIRS=("${BASE_DIR}"/*)

CANCER_DIRS=()
for d in "${ALL_DIRS[@]}"; do
    [ -d "$d" ] || continue
    sample=$(basename "$d")
    if [[ "$sample" != H_* ]]; then
        CANCER_DIRS+=("$d")
    fi
done

if [ "${#HEALTHY_DIRS[@]}" -eq 0 ]; then
    echo "ERROR: No H_* healthy sample directories found."
    exit 1
fi

if [ "${#CANCER_DIRS[@]}" -eq 0 ]; then
    echo "ERROR: No cancer sample directories found."
    exit 1
fi

rm -f "$FINAL_TXT" "$COUNT_TSV"

echo -e "Sample\tPASS_before_H_subtraction\tAfter_H_subtraction\tAfter_gnomAD_AF_filter\tRemoved_by_H_background\tRemoved_by_gnomAD_AF" > "$COUNT_TSV"

HEALTHY_PASS_VCFS=()

for d in "${HEALTHY_DIRS[@]}"; do
    [ -d "$d" ] || continue

    sample=$(basename "$d")
    in_vcf="${d}/${sample}.norm.vcf.gz"
    out_vcf="${TMP_DIR}/${sample}.PASS.sites.vcf.gz"

    if [ ! -f "$in_vcf" ]; then
        echo "ERROR: Missing healthy VCF: $in_vcf"
        exit 1
    fi

    if [ ! -f "${in_vcf}.tbi" ] && [ ! -f "${in_vcf}.csi" ]; then
        tabix -f -p vcf "$in_vcf"
    fi

    bcftools view -f PASS -G "$in_vcf" -Oz -o "$out_vcf"
    tabix -f -p vcf "$out_vcf"

    HEALTHY_PASS_VCFS+=("$out_vcf")
done

H_UNION="${TMP_DIR}/H_union.PASS.sites.vcf.gz"

bcftools concat -a "${HEALTHY_PASS_VCFS[@]}" -Ou \
    | bcftools sort -Ou \
    | bcftools norm -d exact -Oz -o "$H_UNION"

tabix -f -p vcf "$H_UNION"

HEADER_WRITTEN=0
TOTAL_AFTER_GNOMAD=0

for d in "${CANCER_DIRS[@]}"; do
    sample=$(basename "$d")
    echo "Processing ${sample}"

    in_vcf="${d}/${sample}.norm.vcf.gz"
    pass_vcf="${TMP_DIR}/${sample}.PASS.norm.vcf.gz"
    isec_dir="${TMP_DIR}/isec_${sample}"
    clean_vcf="${TMP_DIR}/${sample}.somatic.vcf.gz"
    out_prefix="${TMP_DIR}/${sample}"
    ann_txt="${out_prefix}.hg38_multianno.txt"

    if [ ! -f "$in_vcf" ]; then
        echo "  skipped: missing VCF"
        continue
    fi

    if [ ! -f "${in_vcf}.tbi" ] && [ ! -f "${in_vcf}.csi" ]; then
        tabix -f -p vcf "$in_vcf"
    fi

    bcftools view -f PASS "$in_vcf" -Oz -o "$pass_vcf"
    tabix -f -p vcf "$pass_vcf"

    pass_n=$(bcftools view -H "$pass_vcf" | wc -l)

    rm -rf "$isec_dir"

    # Keep variants present in the cancer PASS VCF but absent from the
    # healthy background VCF. Use exact CHROM, POS, REF and ALT matching.
    bcftools isec \
        -n~10 \
        -c none \
        -p "$isec_dir" \
        "$pass_vcf" \
        "$H_UNION"

    bgzip -f "${isec_dir}/0000.vcf"
    mv "${isec_dir}/0000.vcf.gz" "$clean_vcf"
    tabix -f -p vcf "$clean_vcf"

    somatic_n=$(bcftools view -H "$clean_vcf" | wc -l)
    removed_h_n=$((pass_n - somatic_n))

    if [ "$somatic_n" -eq 0 ]; then
        echo -e "${sample}\t${pass_n}\t${somatic_n}\t0\t${removed_h_n}\t0" >> "$COUNT_TSV"
        continue
    fi

    perl "${ANNOVAR}/table_annovar.pl" \
        --vcfinput "$clean_vcf" \
        "$HUMANDB" \
        --buildver hg38 \
        --outfile "$out_prefix" \
        --remove \
        --protocol refGene,clinvar_20221231,gnomad30_genome,dbnsfp42a,cosmic70 \
        --operation g,f,f,f,f \
        --nastring . \
        --thread "$THREADS" \
        >/dev/null

    if [ ! -f "$ann_txt" ]; then
        echo "  WARNING: ANNOVAR output missing for $sample"
        continue
    fi

    if [ "$HEADER_WRITTEN" -eq 0 ]; then
        head -n 1 "$ann_txt" | awk 'BEGIN{OFS="\t"} {print "Sample", $0}' > "$FINAL_TXT"
        HEADER_WRITTEN=1
    fi

    after_gnomad_n=$(
        awk -F'\t' -v OFS='\t' -v s="$sample" -v out="$FINAL_TXT" '
            NR==1 {
                af_col = 0
                for (i=1; i<=NF; i++) {
                    if ($i == "AF_raw") af_col = i
                }
                if (af_col == 0) {
                    print "ERROR: AF_raw column not found in ANNOVAR output" > "/dev/stderr"
                    exit 1
                }
                next
            }
            {
                af = $af_col
                if (af == "." || af == "" || af + 0 < 0.001) {
                    print s, $0 >> out
                    kept++
                }
            }
            END {
                print kept + 0
            }
        ' "$ann_txt"
    )

    removed_gnomad_n=$((somatic_n - after_gnomad_n))
    TOTAL_AFTER_GNOMAD=$((TOTAL_AFTER_GNOMAD + after_gnomad_n))

    echo -e "${sample}\t${pass_n}\t${somatic_n}\t${after_gnomad_n}\t${removed_h_n}\t${removed_gnomad_n}" >> "$COUNT_TSV"
done

if [ "$HEADER_WRITTEN" -eq 0 ]; then
    echo "No variants after PASS filtering and healthy-background subtraction." > "$FINAL_TXT"
elif [ "$TOTAL_AFTER_GNOMAD" -eq 0 ]; then
    echo "WARNING: No variants remained after gnomAD AF filtering."
fi

echo "Done."
echo "$FINAL_TXT"
echo "$COUNT_TSV"