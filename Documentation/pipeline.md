#!/bin/bash
# ============================================================
# SMA WES PIPELINE (Chromosome 5 only)
# Sample: SRR2038218
# Reference: GRCh38 chr5
# Author: Nishitha N
# ============================================================

set -euo pipefail

THREADS=4
SAMPLE=SRR2038218
REF=chr5.fa
WORKDIR=$(pwd)
RAW=Raw_Data
OUT=Outputs

mkdir -p ${RAW} ${OUT}
cd ${OUT}

# ------------------------------------------------------------
# 1. Download reference genome (Chromosome 5)
# ------------------------------------------------------------
wget -nc https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_assembly_structure/Primary_Assembly/assembled_chromosomes/FASTA/chr5.fna.gz

gunzip -f chr5.fna.gz
mv chr5.fna chr5.fa

# Index reference
bwa index ${REF}
samtools faidx ${REF}

docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk CreateSequenceDictionary -R /data/${REF} -O /data/chr5.dict

# ------------------------------------------------------------
# 2. Download FASTQ files
# ------------------------------------------------------------
cd ${WORKDIR}/${RAW}

wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR203/008/${SAMPLE}/${SAMPLE}_1.fastq.gz
wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR203/008/${SAMPLE}/${SAMPLE}_2.fastq.gz

# Subsample reads (300k)
seqtk sample -s 123 ${SAMPLE}_1.fastq.gz 300000 > ${SAMPLE}_1_300k.fastq.gz
seqtk sample -s 123 ${SAMPLE}_2.fastq.gz 300000 > ${SAMPLE}_2_300k.fastq.gz

# ------------------------------------------------------------
# 3. Quality Control
# ------------------------------------------------------------
fastqc -o ${WORKDIR}/${OUT} ${SAMPLE}_1_300k.fastq.gz ${SAMPLE}_2_300k.fastq.gz

# ------------------------------------------------------------
# 4. Alignment
# ------------------------------------------------------------
cd ${WORKDIR}/${OUT}

bwa mem -t ${THREADS} \
  -R "@RG\tID:${SAMPLE}\tPL:ILLUMINA\tSM:${SAMPLE}" \
  ${REF} \
  ${WORKDIR}/${RAW}/${SAMPLE}_1_300k.fastq.gz \
  ${WORKDIR}/${RAW}/${SAMPLE}_2_300k.fastq.gz \
  > ${SAMPLE}.sam

# ------------------------------------------------------------
# 5. BAM Processing
# ------------------------------------------------------------
samtools sort ${SAMPLE}.sam -o ${SAMPLE}.sorted.bam
samtools index ${SAMPLE}.sorted.bam

# Mark duplicates
sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk MarkDuplicatesSpark \
  -I /data/${SAMPLE}.sam \
  -O /data/${SAMPLE}.sorted.dedup.bam

samtools index ${SAMPLE}.sorted.dedup.bam
rm ${SAMPLE}.sam

# ------------------------------------------------------------
# 6. Known sites preparation (dbSNP chr5)
# ------------------------------------------------------------
wget -nc https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf.gz

bcftools view -r chr5 Homo_sapiens_assembly38.dbsnp138.vcf.gz -Oz -o known_sites_chr5.vcf.gz
bcftools index known_sites_chr5.vcf.gz

# Rename contig to NCBI format
cat > contig_rename.txt <<EOF
chr5	NC_000005.10
EOF

bcftools annotate --rename-chrs contig_rename.txt \
  -Oz -o known_sites_chr5_NC.vcf.gz known_sites_chr5.vcf.gz

bcftools index known_sites_chr5_NC.vcf.gz

# ------------------------------------------------------------
# 7. Base Quality Score Recalibration (BQSR)
# ------------------------------------------------------------
sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk BaseRecalibrator \
  -I /data/${SAMPLE}.sorted.dedup.bam \
  -R /data/${REF} \
  --known-sites /data/known_sites_chr5_NC.vcf.gz \
  -O /data/${SAMPLE}.recal_data.table

sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk ApplyBQSR \
  -I /data/${SAMPLE}.sorted.dedup.bam \
  -R /data/${REF} \
  --bqsr-recal-file /data/${SAMPLE}.recal_data.table \
  -O /data/${SAMPLE}.sorted.dedup.BQSR.bam

# ------------------------------------------------------------
# 8. Variant Calling
# ------------------------------------------------------------
sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk HaplotypeCaller \
  -R /data/${REF} \
  -I /data/${SAMPLE}.sorted.dedup.BQSR.bam \
  -O /data/${SAMPLE}.raw.vcf

# ------------------------------------------------------------
# 9. Variant Selection and Filtering
# ------------------------------------------------------------
sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk SelectVariants \
  --select-type SNP \
  -V /data/${SAMPLE}.raw.vcf \
  -O /data/${SAMPLE}.raw_snps.vcf

sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk VariantFiltration \
  -R /data/${REF} \
  -V /data/${SAMPLE}.raw_snps.vcf \
  -O /data/${SAMPLE}.filtered_snps.vcf \
  --filter-name "QD" --filter "QD < 2.0" \
  --filter-name "FS" --filter "FS > 60.0" \
  --filter-name "MQ" --filter "MQ < 40.0"

sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk SelectVariants \
  --exclude-filtered \
  -V /data/${SAMPLE}.filtered_snps.vcf \
  -O /data/${SAMPLE}.analysis_ready_snps.vcf

# ------------------------------------------------------------
# 10. ANNOVAR Input Preparation
# ------------------------------------------------------------
sudo docker run --rm -v "$PWD":/data bioinfochrustrasbourg/annovar:latest \
  perl ./convert2annovar.pl \
  -format vcf4 /data/${SAMPLE}.analysis_ready_snps.vcf \
  -outfile /data/${SAMPLE}.avinput

# ------------------------------------------------------------
# Pipeline completed
# ------------------------------------------------------------
echo "Pipeline completed successfully for ${SAMPLE}"
