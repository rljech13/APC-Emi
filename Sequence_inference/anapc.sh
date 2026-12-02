#!/bin/bash

# Anapc D. valentini ##############################
# D. valentini genome is already indexed

STAR --runThreadN 32 \
--genomeDir ./anapc_STARidx_Dv \
--readFilesIn ./dv1_1_trimmed.fastq.gz \
--outFileNamePrefix ./star/anapc_dv1_1_trimmed \
--outTmpDir ./star_tmp \
--readFilesCommand zcat

samtools sort -u -O bam ./star/anapc_dv1_1_trimmedAligned.out.sam > ./star/anapc_dv1_1_sorted.bam 
samtools index -@ 32 -b -o ./star/anapc_dv1_1_sorted.bam.bai ./star/anapc_dv1_1_sorted.bam

# Check coverage in IGV, select thresholds

bcftools mpileup -d 100000 -f ./anapc_Dval_genomic.fasta ./star/anapc_dv1_1_sorted.bam | bcftools call -c -Ob > ./anapc_dv1_1.bcf
bcftools index ./anapc_dv1_1.bcf 
bcftools consensus ./anapc_dv1_1.bcf -f ./anapc_Dval_genomic.fasta -i 'DP > 4' > ./anapc_dv1_1_mutated.fasta

samtools depth ./star/anapc_dv1_1_sorted.bam > anapc_dval_coverage.txt
awk '$3 < 10 {print $1"\t"$2-1"\t"$2}' anapc_dval_coverage.txt > anapc_dval_mask.txt # Mask low-coverage positions

bedtools maskfasta -fi ./anapc_dv1_1_mutated.fasta -bed anapc_dval_mask.txt -fo ./anapc_dv1_1_mutated_masked.fasta -mc .

# Anapc D. nairensis #################
# D. valentini reference gene

STAR --runThreadN 32 \
--genomeDir ./anapc_STARidx_Dv \
--readFilesIn ./dn4_1_trimmed.fastq.gz \
--outFileNamePrefix ./star/anapc_dn4_1_trimmed \
--outTmpDir /home/onikolaev/Desktop/star_tmp \
--readFilesCommand zcat

samtools sort -u -O bam ./star/anapc_dn4_1_trimmedAligned.out.sam > ./star/anapc_dn4_1_sorted.bam 
samtools index -@ 32 -b -o ./star/anapc_dn4_1_sorted.bam.bai ./star/anapc_dn4_1_sorted.bam

# There is a bug in bcftools consensus: it returns only consensus for the first chromosome, so we manually switched the order of Anapc proteins in the fasta file

bcftools mpileup -d 100000 -f ./Anapc_Dval.fasta ./star/anapc_dn4_1_sorted.bam | bcftools call -c -Ob > ./anapc_dn4_1.bcf
bcftools index ./anapc_dn4_1.bcf
bcftools consensus ./anapc_dn4_1.bcf -f ./Anapc_Dval.fasta -i 'DP > 4' > ./anapc_dn4_1_mutated.fasta

samtools depth ./star/anapc_dn4_1_sorted.bam > anapc_dnai_coverage.txt
awk '$3 < 10 {print $1"\t"$2-1"\t"$2}' anapc_dnai_coverage.txt > anapc_dnai_mask.txt # Mask low-coverage positions

bedtools maskfasta -fi ./anapc_dn4_1_mutated.fasta -bed anapc_dnai_mask.txt -fo ./anapc2_dn4_1_mutated_masked.fasta -mc .
