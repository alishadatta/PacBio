#!/bin/bash
#SBATCH --job-name=pacbio_sv
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=pacbio_sv_%j.log

module load miniforge
conda activate pacbio

REF="Col-CEN_v1.2.fasta"

echo "Starting T8 alignment and SV calling..."
minimap2 -ax map-hifi -t 8 $REF SRR33697456_subreads.fastq.gz | samtools sort -@ 8 -o T8_aligned.bam
samtools index T8_aligned.bam
sniffles --input T8_aligned.bam --vcf T8_svs.vcf --threads 8

echo "Starting F8 alignment and SV calling..."
minimap2 -ax map-hifi -t 8 $REF SRR33697457_subreads.fastq.gz | samtools sort -@ 8 -o F8_aligned.bam
samtools index F8_aligned.bam
sniffles --input F8_aligned.bam --vcf F8_svs.vcf --threads 8

echo "Stage 1 complete!"
