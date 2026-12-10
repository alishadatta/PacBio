# Download Alessandro Valisi's Scripts from here: https://zenodo.org/records/17185110
# Download Col-CEN FASTA from here: https://github.com/schatzlab/Col-CEN/blob/main/v1.2/Col-CEN_v1.2.fasta.gz?googsrc=ai-uk
# Get PacBio Reads
# Create Conda Environment: 
  conda create -n pacbio -c bioconda -c conda-forge sra-tools minimap2=2.28 sniffles=2.6.2 hifiasm samtools quast
conda activate pacbio
conda install -y -c conda-forge -c bioconda ragtag r-base r-circlize r-dplyr r-rcolorbrewer
conda activate pacbio
conda install -y -c conda-forge -c bioconda ragtag r-base r-circlize r-dplyr r-rcolorbrewer
