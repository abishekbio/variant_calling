#!/usr/bin/env bash
#
# Demonstration germline short-variant workflow for SRR062635 paired-end WGS.
# Runs FastQC -> BWA-MEM -> coordinate sort -> MarkDuplicates -> BQSR ->
# HaplotypeCaller/GenotypeGVCFs -> SNP/INDEL filtering -> VEP -> TSV export.
#
# Run from any directory:
#   bash scripts/07_srr062635_full_pipeline.sh
#
# Override defaults with environment variables:
#   PROJECT_DIR, SAMPLE, THREADS, JAVA_MEM, REF, KNOWN_SITES, VEP,
#   VEP_CACHE, READ1, READ2
#
# Research/learning workflow only; not clinically validated.

set -Eeuo pipefail

PROJECT_DIR="${PROJECT_DIR:-$(pwd)}"
SAMPLE="${SAMPLE:-SRR062635}"
THREADS="${THREADS:-4}"
JAVA_MEM="${JAVA_MEM:-3g}"

READS_DIR="${READS_DIR:-${PROJECT_DIR}/data}"
ALIGNED_DIR="${ALIGNED_DIR:-${PROJECT_DIR}/aligned_reads}"
RESULTS_DIR="${RESULTS_DIR:-${PROJECT_DIR}/results}"
QC_DIR="${QC_DIR:-${PROJECT_DIR}/qc}"

REF="${REF:-${PROJECT_DIR}/reference/hg38.fa}"
KNOWN_SITES="${KNOWN_SITES:-${PROJECT_DIR}/reference/Homo_sapiens_assembly38.dbsnp138.vcf}"
VEP="${VEP:-vep}"
VEP_CACHE="${VEP_CACHE:-${HOME}/.vep}"

READ1="${READ1:-${READS_DIR}/${SAMPLE}_1.fastq.gz}"
READ2="${READ2:-${READS_DIR}/${SAMPLE}_2.fastq.gz}"

mkdir -p "${READS_DIR}" "${ALIGNED_DIR}" "${RESULTS_DIR}" "${QC_DIR}" "${RESULTS_DIR}/vep" "${PROJECT_DIR}/logs"

LOG_FILE="${PROJECT_DIR}/logs/${SAMPLE}_pipeline.log"
exec > >(tee -a "${LOG_FILE}") 2>&1

die() { echo "ERROR: $*" >&2; exit 1; }
require_tool() { command -v "$1" >/dev/null 2>&1 || die "Required tool not found in PATH: $1"; }

echo "[$(date)] Starting pipeline for ${SAMPLE}"
echo "Project directory: ${PROJECT_DIR}"

for tool in fastqc bwa samtools gatk bcftools; do
    require_tool "$tool"
done
command -v "${VEP}" >/dev/null 2>&1 || die "VEP executable not found: ${VEP}"

[[ -s "${READ1}" ]] || die "Read 1 not found or empty: ${READ1}"
[[ -s "${READ2}" ]] || die "Read 2 not found or empty: ${READ2}"
[[ -s "${REF}" ]] || die "Reference FASTA not found: ${REF}"
[[ -s "${REF}.fai" ]] || die "Reference FASTA index missing: ${REF}.fai (run samtools faidx)"
[[ -s "${KNOWN_SITES}" ]] || die "Known-sites VCF not found: ${KNOWN_SITES}"
[[ -s "${KNOWN_SITES}.idx" || -s "${KNOWN_SITES}.tbi" ]] || echo "WARNING: known-sites index not found beside VCF; confirm GATK can read it."

# BWA index files are expected beside the reference.
[[ -s "${REF}.bwt" || -s "${REF}.0123" ]] || die "BWA index not found for ${REF}; run bwa index ${REF}"

echo "STEP 1/9: FastQC"
fastqc -t "${THREADS}" -o "${QC_DIR}" "${READ1}" "${READ2}"

echo "STEP 2/9: BWA-MEM alignment and coordinate sorting"
SORTED_BAM="${ALIGNED_DIR}/${SAMPLE}.sorted.bam"
bwa mem -t "${THREADS}" \
    -R "@RG\\tID:${SAMPLE}\\tSM:${SAMPLE}\\tPL:ILLUMINA" \
    "${REF}" "${READ1}" "${READ2}" \
    | samtools sort -@ "${THREADS}" -o "${SORTED_BAM}" -
samtools index "${SORTED_BAM}"
samtools quickcheck -v "${SORTED_BAM}" || die "Sorted BAM failed samtools quickcheck"

echo "STEP 3/9: Mark duplicates"
DEDUP_BAM="${ALIGNED_DIR}/${SAMPLE}.markdup.bam"
gatk --java-options "-Xmx${JAVA_MEM}" MarkDuplicates \
    -I "${SORTED_BAM}" \
    -O "${DEDUP_BAM}" \
    -M "${ALIGNED_DIR}/${SAMPLE}.markdup.metrics.txt" \
    --CREATE_INDEX true

echo "STEP 4/9: Base quality score recalibration"
RECAL_TABLE="${ALIGNED_DIR}/${SAMPLE}.recal.table"
BQSR_BAM="${ALIGNED_DIR}/${SAMPLE}.recal.bam"
gatk --java-options "-Xmx${JAVA_MEM}" BaseRecalibrator \
    -R "${REF}" -I "${DEDUP_BAM}" \
    --known-sites "${KNOWN_SITES}" -O "${RECAL_TABLE}"
gatk --java-options "-Xmx${JAVA_MEM}" ApplyBQSR \
    -R "${REF}" -I "${DEDUP_BAM}" \
    --bqsr-recal-file "${RECAL_TABLE}" -O "${BQSR_BAM}"
samtools index "${BQSR_BAM}"
samtools quickcheck -v "${BQSR_BAM}" || die "BQSR BAM failed samtools quickcheck"

echo "STEP 5/9: Alignment and insert-size metrics"
gatk --java-options "-Xmx${JAVA_MEM}" CollectAlignmentSummaryMetrics \
    R="${REF}" I="${BQSR_BAM}" O="${ALIGNED_DIR}/${SAMPLE}.alignment_metrics.txt"
gatk --java-options "-Xmx${JAVA_MEM}" CollectInsertSizeMetrics \
    INPUT="${BQSR_BAM}" OUTPUT="${ALIGNED_DIR}/${SAMPLE}.insert_size_metrics.txt" \
    HISTOGRAM_FILE="${ALIGNED_DIR}/${SAMPLE}.insert_size_histogram.pdf"

echo "STEP 6/9: GATK HaplotypeCaller and genotyping"
GVCF="${RESULTS_DIR}/${SAMPLE}.g.vcf.gz"
RAW_VCF="${RESULTS_DIR}/${SAMPLE}.raw.vcf.gz"
gatk --java-options "-Xmx${JAVA_MEM}" HaplotypeCaller \
    -R "${REF}" -I "${BQSR_BAM}" -O "${GVCF}" -ERC GVCF
gatk --java-options "-Xmx${JAVA_MEM}" GenotypeGVCFs \
    -R "${REF}" -V "${GVCF}" -O "${RAW_VCF}"

echo "STEP 7/9: Separate and hard-filter SNPs and INDELs"
RAW_SNPS="${RESULTS_DIR}/raw_snps.vcf.gz"
RAW_INDELS="${RESULTS_DIR}/raw_indels.vcf.gz"
gatk SelectVariants -R "${REF}" -V "${RAW_VCF}" --select-type-to-include SNP -O "${RAW_SNPS}"
gatk SelectVariants -R "${REF}" -V "${RAW_VCF}" --select-type-to-include INDEL -O "${RAW_INDELS}"

FILTERED_SNPS="${RESULTS_DIR}/filtered_snps.vcf.gz"
FILTERED_INDELS="${RESULTS_DIR}/filtered_indels.vcf.gz"
gatk VariantFiltration -R "${REF}" -V "${RAW_SNPS}" -O "${FILTERED_SNPS}" \
    --filter-name "QD_filter" --filter "QD < 2.0" \
    --filter-name "FS_filter" --filter "FS > 60.0" \
    --filter-name "MQ_filter" --filter "MQ < 40.0" \
    --filter-name "SOR_filter" --filter "SOR > 4.0" \
    --filter-name "MQRankSum_filter" --filter "MQRankSum < -12.5" \
    --filter-name "ReadPosRankSum_filter" --filter "ReadPosRankSum < -8.0"
gatk VariantFiltration -R "${REF}" -V "${RAW_INDELS}" -O "${FILTERED_INDELS}" \
    --filter-name "QD_filter" --filter "QD < 2.0" \
    --filter-name "FS_filter" --filter "FS > 200.0" \
    --filter-name "SOR_filter" --filter "SOR > 10.0"

PASS_SNPS="${RESULTS_DIR}/analysis_ready_snps.vcf.gz"
PASS_INDELS="${RESULTS_DIR}/analysis_ready_indels.vcf.gz"
gatk SelectVariants --exclude-filtered -V "${FILTERED_SNPS}" -O "${PASS_SNPS}"
gatk SelectVariants --exclude-filtered -V "${FILTERED_INDELS}" -O "${PASS_INDELS}"

echo "NOTE: These are site-level hard filters. Genotype-level DP/GQ filtering is intentionally not performed here."
echo "NOTE: The example hard-filter thresholds are not universal; review them for the assay, coverage and dataset."

echo "STEP 8/9: VEP annotation (offline GRCh38 cache)"
[[ -d "${VEP_CACHE}/homo_sapiens" ]] || die "VEP cache directory not found under ${VEP_CACHE}/homo_sapiens"
"${VEP}" --cache --offline --dir_cache "${VEP_CACHE}" --assembly GRCh38 \
    --everything --vcf --force_overwrite \
    -i "${PASS_SNPS}" -o "${RESULTS_DIR}/vep/annotated_snps.vcf"
"${VEP}" --cache --offline --dir_cache "${VEP_CACHE}" --assembly GRCh38 \
    --everything --vcf --force_overwrite \
    -i "${PASS_INDELS}" -o "${RESULTS_DIR}/vep/annotated_indels.vcf"

echo "STEP 9/9: Export selected VEP CSQ fields to headed TSV"
bcftools +split-vep "${RESULTS_DIR}/vep/annotated_snps.vcf" \
    -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%QUAL\\t%FILTER\\t%SYMBOL\\t%Gene\\t%Consequence\\t%IMPACT\\t%Feature\\t%BIOTYPE\\t%HGVSc\\t%HGVSp\\t%CANONICAL\\t%MANE_SELECT\\t%SIFT\\t%PolyPhen\\t%gnomADe_AF\\t%gnomADg_AF\\t%MAX_AF\\t%CLIN_SIG\\t%PHENO\\n' -d \
    | awk 'BEGIN {print "CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tSYMBOL\\tGene\\tConsequence\\tIMPACT\\tFeature\\tBIOTYPE\\tHGVSc\\tHGVSp\\tCANONICAL\\tMANE_SELECT\\tSIFT\\tPolyPhen\\tgnomADe_AF\\tgnomADg_AF\\tMAX_AF\\tCLIN_SIG\\tPHENO"} {print}' \
    > "${RESULTS_DIR}/vep/annotated_snps_with_header.tsv"

bcftools +split-vep "${RESULTS_DIR}/vep/annotated_indels.vcf" \
    -f '%CHROM\\t%POS\\t%ID\\t%REF\\t%ALT\\t%QUAL\\t%FILTER\\t%SYMBOL\\t%Gene\\t%Consequence\\t%IMPACT\\t%Feature\\t%BIOTYPE\\t%HGVSc\\t%HGVSp\\t%CANONICAL\\t%MANE_SELECT\\t%SIFT\\t%PolyPhen\\t%gnomADe_AF\\t%gnomADg_AF\\t%MAX_AF\\t%CLIN_SIG\\t%PHENO\\n' -d \
    | awk 'BEGIN {print "CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tSYMBOL\\tGene\\tConsequence\\tIMPACT\\tFeature\\tBIOTYPE\\tHGVSc\\tHGVSp\\tCANONICAL\\tMANE_SELECT\\tSIFT\\tPolyPhen\\tgnomADe_AF\\tgnomADg_AF\\tMAX_AF\\tCLIN_SIG\\tPHENO"} {print}' \
    > "${RESULTS_DIR}/vep/annotated_indels_with_header.tsv"

echo "Variant counts:"
bcftools view -H "${RAW_VCF}" | wc -l
bcftools view -H "${PASS_SNPS}" | wc -l
bcftools view -H "${PASS_INDELS}" | wc -l

echo "Pipeline completed: $(date)"
echo "Log: ${LOG_FILE}"
echo "SNP TSV: ${RESULTS_DIR}/vep/annotated_snps_with_header.tsv"
echo "INDEL TSV: ${RESULTS_DIR}/vep/annotated_indels_with_header.tsv"
