

#This function was ran beforehand to rename ".deduplicated.bam" files to ".bam" files

for file in *.deduplicated.bam; do
    mv "$file" "${file%.deduplicated.bam}.bam"
done

#converting .sam to .bam

work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=3009_converting_sam_to_bam.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 10
#SBATCH -t 12:00:00
#SBATCH -J 3009_converting_sam_to_bam
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 3009_converting_sam_to_bam.sh-%j.out
#SBATCH -e 3009_converting_sam_to_bam.sh-%j.error

cd /proj/uppstore2018152/josh_bisul/RRBS_immune25

module load bioinfo-tools bismark/0.23.1 samtools

for file in *.sam.gz; do
    zcat "$file" | samtools view -S -b - > "${file%.sam.gz}.bam"
done

work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=07_bismark_summary.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 2
#SBATCH -t 12:00:00
#SBATCH -J 07_bismark_summary
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 07_bismark_summary-%j.out
#SBATCH -e 07_bismark_summary-%j.error

cd /proj/uppstore2018152/josh_bisul/RRBS_immune25

bam_files=$(ls *bam)

module load bioinfo-tools bismark/0.23.1 samtools

bismark2summary $bam_files


