#!/bin/bash

# Generate D. valentini genome index
STAR --runThreadN 8 --runMode genomeGenerate \
--genomeDir ./cdc20_STARidx_Dv \
--genomeFastaFiles ./Cdc20_Dval_genomic.fasta \
--genomeSAindexNbases 5

# Cdc20 D. valentini ###########################################
STAR --runThreadN 32 \
--genomeDir ./cdc20_STARidx_Dv \
--readFilesIn ./dv1_1_trimmed.fastq.gz \
--outFileNamePrefix ./star/cdc20_dv1_1_trimmed \
--outTmpDir ./star_tmp \
--readFilesCommand zcat

samtools sort -u -O bam ./star/cdc20_dv1_1_trimmedAligned.out.sam > ./star/cdc20_dv1_1_sorted.bam 
samtools index -@ 32 -b -o ./star/cdc20_dv1_1_sorted.bam.bai ./star/cdc20_dv1_1_sorted.bam

bcftools mpileup -d 100000 -f ./Cdc20_Dval_genomic.fasta ./star/cdc20_dv1_1_sorted.bam | bcftools call -c -Ob > ./cdc20_dv1_1.bcf
bcftools index ./cdc20_dv1_1.bcf 
bcftools consensus ./cdc20_dv1_1.bcf -f ./Cdc20_Dval_genomic.fasta -i 'DP > 24' > ./cdc20_dv1_1_mutated.fasta

samtools depth ./star/cdc20_dv1_1_sorted.bam > cdc20_dval_coverage.txt
awk '$3 < 50 {print $1"\t"$2-1"\t"$2}' cdc20_dval_coverage.txt > cdc20_dval_mask.txt # Mask low-coverage positions

bedtools maskfasta -fi ./cdc20_dv1_1_mutated.fasta -bed cdc20_dval_mask.txt -fo ./cdc20_dv1_1_mutated_masked.fasta -mc .


# Cdc20 D. nairensis ######################
# D. valentini reference gene

#STAR
STAR --runThreadN 32 \
--genomeDir ./cdc20_STARidx_Dv \
--readFilesIn ./dn4_1_trimmed.fastq.gz \
--outFileNamePrefix ./star/cdc20_dn4_1_trimmed \
--outTmpDir ./star_tmp \
--readFilesCommand zcat

samtools sort -u -O bam ./star/cdc20_dn4_1_trimmedAligned.out.sam > ./star/cdc20_dn4_1_sorted.bam 
samtools index -@ 32 -b -o ./star/cdc20_dn4_1_sorted.bam.bai ./star/cdc20_dn4_1_sorted.bam

bcftools mpileup -d 100000 -f ./Cdc20_Dval_genomic.fasta ./star/cdc20_dn4_1_sorted.bam | bcftools call -c -Ob > ./cdc20_dn4_1.bcf
bcftools index ./cdc20_dn4_1.bcf
bcftools consensus ./cdc20_dn4_1.bcf -f ./Cdc20_Dval_genomic.fasta -i 'DP > 24' > ./cdc20_dn4_1_mutated.fasta

samtools depth ./star/cdc20_dn4_1_sorted.bam > cdc20_dnai_coverage.txt
awk '$3 < 50 {print $1"\t"$2-1"\t"$2}' cdc20_dnai_coverage.txt > cdc20_dnai_mask.txt # Mask low-coverage positions

bedtools maskfasta -fi ./cdc20_dn4_1_mutated.fasta -bed cdc20_dnai_mask.txt -fo ./cdc20_dn4_1_mutated_masked.fasta -mc .
