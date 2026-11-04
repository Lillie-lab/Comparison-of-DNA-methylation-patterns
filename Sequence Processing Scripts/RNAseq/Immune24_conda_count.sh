###removing the empty gene_id cells issues###
grep -v 'gene_id ""' GCF_009819535.1_rLacAgi1.pri_genomic.gtf > new_GCF_009819535.1_rLacAgi1.pri_genomic.gtf

###bam_files extracted by ###
find . -name "*.out.bam" -type f -exec cp {} ./bam_files/ \;
### asks for permission###
find . -name "*.out.bam" -type f -ok cp {} ./bam_files/ \;

work_dir=/proj/uppstore2018152/josh_RNA/DE_scripts
file_name=Immune24_conda_count.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 10
#SBATCH -t 1-00:00:00
#SBATCH -J Immune24_conda_count
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o Immune24_conda_count-%j.out
#SBATCH -e Immune24_conda_count-%j.error

#####bam_files all copied to one directory###
cd /proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/bam_files
module load bioinfo-tools subread

featureCounts -a /proj/uppstore2018152/josh_RNA/genome/new_GCF_009819535.1_rLacAgi1.pri_genomic.gtf -o Immune24_count_data.out -p -T 8 *.sortedByCoord.out.bam

### -p tells subread to use paired end data###