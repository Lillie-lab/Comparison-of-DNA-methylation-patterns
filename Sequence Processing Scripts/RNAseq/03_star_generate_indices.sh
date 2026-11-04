work_dir=/proj/uppstore2018152/josh_RNA/scripts
file_name=STAR_generate_indices.sh

#!/bin/bash

#SBATCH -A naiss2023-22-331
#SBATCH -p core
#SBATCH -n 10
#SBATCH -t 1-00:00:00
#SBATCH -J STAR_generate_indices
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o STAR_generate_indices-%j.out
#SBATCH -e STAR_generate_indices-%j.error

module load bioinfo-tools star

STAR \
	--runThreadN 20 \
	--runMode genomeGenerate \
	--genomeDir /crex/proj/uppstore2018152/josh_RNA/STAR_generate_indices/ \
	--genomeFastaFiles /proj/snic2020-16-217/ncbi/GCF_009819535.1_rLacAgi1.pri_genomic.fna \
	--sjdbGTFfile /proj/snic2020-16-217/ncbi/GCF_009819535.1_rLacAgi1.pri_genomic.gtf \
	--sjdbOverhang 149 
