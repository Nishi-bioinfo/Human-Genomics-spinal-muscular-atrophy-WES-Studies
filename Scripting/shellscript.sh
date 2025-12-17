#!/bin/bash
set -euo pipefail

############################################
# SMA WES Pipeline – Chromosome 5 (GRCh38)
# Sample: SRR2038218
############################################

# -----------------------------
# 1. Tool & Environment Setup
# -----------------------------
# (Assumes system packages already installed)

# -----------------------------
# 2. Directory Structure
# -----------------------------
mkdir -p Raw_Data Outputs/humandb

# -----------------------------
# 3. Download FASTQ (paired-end)
# -----------------------------
cd Raw_Data
wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR203/008/SRR2038218/SRR2038218_1.fastq.gz
wget -nc ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR203/008/SRR2038218/SRR2038218_2.fastq.gz

# Subsample reads (300k) for demo
seqtk sample -s 123 SRR2038218_1.fastq.gz 300000 > SRR2038218_1_300k.fastq.gz
seqtk sample -s 123 SRR2038218_2.fastq.gz 300000 > SRR2038218_2_300k.fastq.gz

rm SRR2038218_1.fastq.gz SRR2038218_2.fastq.gz
cd ..

# -----------------------------
# 4. Download Chromosome 5 Reference
# -----------------------------
wget -nc https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_assembly_structure/Primary_Assembly/assembled_chromosomes/FASTA/chr5.fna.gz
gunzip chr5.fna.gz
mv chr5.fna Outputs/chr5.fa

# -----------------------------
# 5. Reference Indexing
# -----------------------------
cd Outputs
bwa index chr5.fa
samtools faidx chr5.fa
sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk CreateSequenceDictionary \
  -R /data/chr5.fa \
  -O /data/chr5.dict

# -----------------------------
# 6. Alignment
# -----------------------------
bwa mem -t 4 -R "@RG\tID:SRR2038218\tPL:ILLUMINA\tSM:SRR2038218" \
  chr5.fa \
  ../Raw_Data/SRR2038218_1_300k.fastq.gz \
  ../Raw_Data/SRR2038218_2_300k.fastq.gz > SRR2038218.sam

samtools sort SRR2038218.sam -o SRR2038218.sorted.bam
samtools index SRR2038218.sorted.bam
rm SRR2038218.sam

# -----------------------------
# 7. Mark Duplicates
# -----------------------------
sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk MarkDuplicatesSpark \
  -I /data/SRR2038218.sorted.bam \
  -O /data/SRR2038218.sorted.dedup.bam

samtools index SRR2038218.sorted.dedup.bam

# -----------------------------
# 8. Known Sites (dbSNP chr5)
# -----------------------------
wget -nc https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf.gz
bcftools view -r chr5 Homo_sapiens_assembly38.dbsnp138.vcf.gz -Oz -o known_sites_chr5.vcf.gz

cat > contig_rename.txt <<EOF
chr5	NC_000005.10
EOF

bcftools annotate --rename-chrs contig_rename.txt \
  -Oz -o known_sites_chr5_NC.vcf.gz known_sites_chr5.vcf.gz

tabix -p vcf known_sites_chr5_NC.vcf.gz

# -----------------------------
# 9. Base Quality Score Recalibration
# -----------------------------
sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk BaseRecalibrator \
  -I /data/SRR2038218.sorted.dedup.bam \
  -R /data/chr5.fa \
  --known-sites /data/known_sites_chr5_NC.vcf.gz \
  -O /data/SRR2038218.recal_data.table

sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk ApplyBQSR \
  -I /data/SRR2038218.sorted.dedup.bam \
  -R /data/chr5.fa \
  --bqsr-recal-file /data/SRR2038218.recal_data.table \
  -O /data/SRR2038218.sorted.dedup.BQSR.bam

# -----------------------------
# 10. Variant Calling
# -----------------------------
sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk HaplotypeCaller \
  -R /data/chr5.fa \
  -I /data/SRR2038218.sorted.dedup.BQSR.bam \
  -O /data/SRR2038218.raw.vcf

# -----------------------------
# 11. Variant Filtering
# -----------------------------
sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk SelectVariants \
  -R /data/chr5.fa \
  -V /data/SRR2038218.raw.vcf \
  --select-type SNP \
  -O /data/SRR2038218.raw_snps.vcf

sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk VariantFiltration \
  -R /data/chr5.fa \
  -V /data/SRR2038218.raw_snps.vcf \
  -O /data/SRR2038218.filtered_snps.vcf \
  -filter "QD < 2.0" --filter-name QD \
  -filter "FS > 60.0" --filter-name FS \
  -filter "MQ < 40.0" --filter-name MQ

sudo docker run --rm -v "$PWD":/data broadinstitute/gatk:latest \
  gatk SelectVariants \
  --exclude-filtered \
  -V /data/SRR2038218.filtered_snps.vcf \
  -O /data/SRR2038218.analysis_ready_snps.vcf

# -----------------------------
# 12. ANNOVAR Input
# -----------------------------
sudo docker run --rm -v "$PWD":/data bioinfochrustrasbourg/annovar:latest \
  perl ./convert2annovar.pl \
  -format vcf4 /data/SRR2038218.filtered_snps.vcf \
  -outfile /data/SRR2038218.filtered_snps.avinput

echo "Pipeline completed successfully"
