# Arabidopsis PacBio HiFi Structural Variant & Inversion Pipeline

Bioinformatics pipeline for confirming CRISPR-Cas–mediated chromosomal rearrangements in *Arabidopsis thaliana* using PacBio HiFi sequencing.

## Attribution & Data Sources
* **Adapted from:** Rönspies et al. (*Science*, 2025; DOI: `10.1126/science.adz8505`)
* **Original reference-builder & plotting scripts:** Alessandro Valisi ([Zenodo DOI: 10.5281/zenodo.17185110](https://zenodo.org/records/17185110))
* **Practice sequencing dataset:** NCBI BioProject `PRJNA1267949` (`SRR33697456` for line T8; `SRR33697457` for line F8)

---

## 1. Environment Setup (Conda)

Create the environment with the exact tool versions used in the study:

```bash
conda create -y -n pacbio -c conda-forge -c bioconda --override-channels \
  python=3.11 minimap2=2.28 sniffles=2.6.2 hifiasm samtools biopython \
  ragtag r-base r-circlize r-dplyr r-rcolorbrewer
conda activate pacbio
