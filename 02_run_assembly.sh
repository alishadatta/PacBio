#!/bin/bash
#SBATCH --job-name=pacbio_asm
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=pacbio_asm_%j.log

module load miniforge
conda activate pacbio

echo "Assembling T8 (SRR33697456)..."
hifiasm -l0 -o T8_asm -t 8 SRR33697456_subreads.fastq.gz
awk '/^S/{print ">"$2;print $3}' T8_asm.bp.p_ctg.gfa > T8_contigs.fasta

echo "Assembling F8 (SRR33697457)..."
hifiasm -l0 -o F8_asm -t 8 SRR33697457_subreads.fastq.gz
awk '/^S/{print ">"$2;print $3}' F8_asm.bp.p_ctg.gfa > F8_contigs.fasta

echo "Assemblies complete!"
