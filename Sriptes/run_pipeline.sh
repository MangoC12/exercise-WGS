#!/bin/bash
set -euo pipefail
IFS=$'\n\t'
mkdir -p results

###
conda activate WGS_env

# Indexing (reference genome)
minimap2 -d ref/hg38.mmi ref/Homo_sapiens_assembly38.fasta

# align reads to reference genome & convert to bam & sorting
# Tumour
minimap2 -t 8 -ax sr ref/hg38.mmi fq/tumour-chr2_r1.fq.gz fq/tumour-chr2_r2.fq.gz \
  | samtools view -b - \
  | samtools sort -@ 4 -o results/tumour.sorted.bam
# Normal
minimap2 -t 8 -ax sr ref/hg38.mmi fq/normal-chr2_r1.fq.gz fq/normal-chr2_r2.fq.gz \
  | samtools view -b - \
  | samtools sort -@ 4 -o results/normal.sorted.bam

# RG
samtools addreplacerg -r '@RG\tID:normal\tSM:normal' results/normal.sorted.bam \
  | samtools sort -@ 4 -o results/normal.rg.sorted.bam

samtools addreplacerg -r '@RG\tID:tumour\tSM:tumour' results/tumour.sorted.bam \
  | samtools sort -@ 4 -o results/tumour.rg.sorted.bam

#index
samtools index results/normal.rg.sorted.bam
samtools index results/tumour.rg.sorted.bam

###
conda activate bcftools_env
#calling somatic 
awk '!/^@/ {print $1"\t"$2"\t"$3}' ref/wgs_calling_regions.hg38.interval_list > ref/wgs_calling_regions.hg38.bed # list转BED格式，支持bcftools


# mpileup + call
bcftools mpileup -f ref/Homo_sapiens_assembly38.fasta \
  -R ref/wgs_calling_regions.hg38.bed \
  -a FORMAT/AD,FORMAT/DP \
  results/normal.rg.sorted.bam results/tumour.rg.sorted.bam \
  | bcftools call -mv -Oz -o results/raw.vcf.gz

bcftools index results/raw.vcf.gz

# dbSNP138 filtering
bcftools isec -C -w1 -Oz -o results/no_dbSNP.vcf.gz \
  results/raw.vcf.gz ref/Homo_sapiens_assembly38.dbsnp138.vcf.gz

bcftools index results/no_dbSNP.vcf.gz

#Excluding high-frequency mutations in 1000 Genomes 
# 1000G phase1
bcftools isec -C -w1 -Oz -o results/no_dbSNP_no1000G.vcf.gz \
  results/no_dbSNP.vcf.gz ref/1000G_phase1.snps.high_confidence.hg38.vcf.gz

bcftools index results/no_dbSNP_no1000G.vcf.gz

# 1000G phase3
bcftools isec -C -w1 -Oz -o results/no_common.vcf.gz \
  results/no_dbSNP_no1000G.vcf.gz ref/1000G.phase3.integrated.sites_only.no_MATCHED_REV.hg38.vcf.gz
bcftools index results/no_common.vcf.gz

# indels filtering
bcftools isec -C -w1 -Oz -o results/no_common_noindels.vcf.gz \
  results/no_common.vcf.gz ref/Homo_sapiens_assembly38.known_indels.vcf.gz
bcftools index results/no_common_noindels.vcf.gz

#high-conf
bcftools view \
  -i 'GT[0]="0/0" && (GT[1]="0/1" || GT[1]="1/1") && QUAL>20 && FORMAT/DP[1]>5 && FORMAT/AD[0:1]<=1 && FORMAT/AD[1:1]>3' \
  results/no_common_noindels.vcf.gz \
  -Oz -o results/somatic.highconf.vcf.gz
bcftools index results/somatic.highconf.vcf.gz

# view results
# view all
bcftools view results/somatic.highconf.vcf.gz | less -s
# view number
bcftools view results/somatic.highconf.vcf.gz \
  | grep -v '^#' \
  | wc -l 
# view every ALT's basic anotation
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT]\n' results/somatic.highconf.vcf.gz | less 
