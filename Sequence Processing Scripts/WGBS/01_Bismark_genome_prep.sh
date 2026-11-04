work_dir=/proj/uppstore2018152/josh_bisul/scripts
file_name=bismark_genome_prep.sh

for file in *.fna; do
mv "$file" "${file%.fna}.fa"
done

#!/bin/bash

#SBATCH -A snic2022-22-212
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J bismark_genome_prep
#SBATCH --mail-type=NONE
#SBATCH --mail-user=mette.lillie@ebc.uu.se
#SBATCH -o bismark_genome_prep-%j.out
#SBATCH -e bismark_genome_prep-%j.error

proj_dir_2020=/proj/snic2020-16-217/
proj_dir_2018=/proj/uppstore2018152/
josh_dir=$proj_dir_2018"josh_bisul/"
ncbi_dir=$proj_dir_2020"ncbi/"
reference=$ncbi_dir"GCF_009819535.1_rLacAgi1.pri_genomic.fna"
genome_bismar=$josh_dir"genome/"

module load bioinfo-tools bismark/0.23.1

# bismark [options] <genome_folder> {-1 <mates1> -2 <mates2> | <singles>}

bismark_genome_preparation $genome_bismar


