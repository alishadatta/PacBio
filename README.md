# Arabidopsis PacBio HiFi Structural Variant & Inversion Pipeline

Bioinformatics pipeline for confirming CRISPR-Cas–mediated chromosomal rearrangements in *Arabidopsis thaliana* using PacBio HiFi sequencing.

## Attribution & Data Sources
* **Adapted from:** Rönspies et al. (*Science*, 2025; DOI: `10.1126/science.adz8505`)
* **Original reference-builder & plotting scripts:** Alessandro Valisi ([Zenodo DOI: 10.5281/zenodo.17185110](https://zenodo.org/records/17185110))
* **Practice sequencing dataset:** NCBI BioProject `PRJNA1267949` (`SRR33697456` for line T8; `SRR33697457` for line F8)

## 1. Environment Setup (Conda)

Create the environment with the exact tool versions used in the study:

```bash
conda create -y -n pacbio -c conda-forge -c bioconda --override-channels \
  python=3.11 minimap2=2.28 sniffles=2.6.2 hifiasm samtools biopython \
  ragtag r-base r-circlize r-dplyr r-rcolorbrewer
conda activate pacbio
```

## 2. Download Reference & Raw Reads

* **Wild-type Col-0 T2T reference (`Col-CEN_v1.2.fasta`):** Download from [schatzlab/Col-CEN](https://github.com) and unzip with `gunzip Col-CEN_v1.2.fasta.gz`.
* **PacBio HiFi reads:** Download `SRR33697456` and `SRR33697457` from NCBI SRA (`PRJNA1267949`).

## 3. Step-by-Step Workflow

1. **Alignment & SV Calling (`01_run_sv_calling.sh`):** Maps HiFi reads to `Col-CEN_v1.2.fasta` with `minimap2 -ax map-hifi` and calls structural variants (`BND` translocations or `INV` inversions) using `Sniffles2`.
2. **Build Synthetic Reference FASTA (`whole_genome_inversion_maker.py` / `Interchromosomial_maker.py`):** Generates an *in silico* rearranged reference genome containing the expected junction coordinates to verify continuous contig assembly across breakpoints.
3. ***De Novo* Genome Assembly (`02_run_assembly.sh`):** Assembles homozygous lines using `hifiasm -l0` and converts primary unitigs/contigs from `.gfa` to `.fasta`.
4. **Scaffolding & Synteny Plotting (`03_run_circos.sh` & `04_plot_figure_s2.R`):** Scaffolds assembled contigs with `RagTag`, aligns scaffolds against the reference, and generates whole-genome Circos synteny plots.
