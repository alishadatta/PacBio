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
(pacbio) [ltwb0962@login1[aire] practice_F8_T8]$
(pacbio) [ltwb0962@login1[aire] practice_F8_T8]$ ls
make_F8_ref.py  make_ku_ref.py  make_T8_ref.py  plot_F8_figS2A_true.R  plot_Figure_S2_combined.R  plot_T8_figS2B_true.R  run_assembly.sh  run_circos.sh  run_sv_calling.sh
(pacbio) [ltwb0962@login1[aire] practice_F8_T8]$ nano run_assembly.sh
(pacbio) [ltwb0962@login1[aire] practice_F8_T8]$ ls
make_F8_ref.py  make_ku_ref.py  make_T8_ref.py  plot_F8_figS2A_true.R  plot_Figure_S2_combined.R  plot_T8_figS2B_true.R  run_assembly.sh  run_circos.sh  run_sv_calling.sh
(pacbio) [ltwb0962@login1[aire] practice_F8_T8]$ cat run_circos.sh
#!/bin/bash
#SBATCH --job-name=pacbio_circos
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=pacbio_circos_%j.log

module load miniforge
conda activate pacbio

# 1. Scaffold F8 Hifiasm contigs against the synthetic F8 reference (creates Chr*_RagTag scaffolds)
ragtag.py scaffold F8_synthetic_ref.fasta F8_contigs.fasta -o F8_ragtag -t 4

# 2. Align RagTag scaffolds back to wild-type Col-CEN using Minimap2 (PAF format)
minimap2 -x asm5 -t 4 Col-CEN_v1.2.fasta F8_ragtag/ragtag.scaffold.fasta > F8_vs_WT.paf

# 3. Convert PAF alignments (>10 kb blocks) into the exact semicolon-separated CSV format expected by Program_visualization_circos.R
echo "ref_id;query_id;ref_start;ref_end;query_start;query_end;percent_identity" > F8_coords.tabular.csv
awk '$11 >= 10000 && $6 ~ /^Chr[1-5]$/ && $1 ~ /^Chr[1-5]_RagTag$/ {
    pid = sprintf("%.3f", ($10 / $11) * 100);
    print $6";"$1";"$8";"$9";"$3";"$4";"pid
}' F8_vs_WT.paf >> F8_coords.tabular.csv

# 4. Generate the Circos karyotype file (WT Chr1-5 + F8 Chr1-5_RagTag)
samtools faidx F8_ragtag/ragtag.scaffold.fasta
awk '$1 ~ /^Chr[1-5]$/ {print "chr - "$1" "$1" 0 "$2" chr1"}' Col-CEN_v1.2.fasta.fai > F8_karyotype.txt
awk '$1 ~ /^Chr[1-5]_RagTag$/ {print "chr - "$1" "$1" 0 "$2" chr2"}' F8_ragtag/ragtag.scaffold.fasta.fai >> F8_karyotype.txt

# 5. Adapt and run Program_visualization_circos.R to save a PDF
sed -e 's|karyotype_file <- .*|karyotype_file <- "F8_karyotype.txt"|' \
    -e 's|coords_file <- .*|coords_file <- "F8_coords.tabular.csv"|' \
    -e 's|create_circos_plot(karyotype_file, coords_file)|pdf("F8_circos_plot.pdf", width=10, height=10); create_circos_plot(karyotype_file, coords_file); dev.off()|' \
    zenodo_scripts/Program_visualization_circos.R > run_F8_circos.R

Rscript run_F8_circos.R
echo "Circos plot saved to F8_circos_plot.pdf!"
