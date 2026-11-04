work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts/2025
file_name=bismark_loop.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J bismark_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o bismark_loop.out
#SBATCH -e bismark_loop-%j.error


seq_dir=/proj/uppstore2018152/delivery2025_sandlizard_WGBS_merged/merged_data_WGBS_immune_2025/


ls $seq_dir | grep "Sample_" | while read d
do
#echo $d
sampname=`echo $d | cut -d "-" -f 3-`
#echo $sampname
r1=`find $seq_dir$d -name "*_1.fq.gz"`
r2=`find $seq_dir$d -name "*_2.fq.gz"`
cp 2611_bismark_alignment_XXXsampXXX.sh "2611_bismark_alignment_"$sampname".sh"
sed -i "s|XXXsampXXX|$sampname|g" "2611_bismark_alignment_"$sampname".sh"
sed -i "s|XXXR1XXX|$r1|g" "2611_bismark_alignment_"$sampname".sh"
sed -i "s|XXXR2XXX|$r2|g" "2611_bismark_alignment_"$sampname".sh"
sbatch  "2611_bismark_alignment_"$sampname".sh"
done

work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts/2025
file_name=2611_bismark_alignment_XXXsampXXX.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 20
#SBATCH -t 2-00:00:00
#SBATCH -J 2611_bismark_alignment_XXXsampXXX
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2611_bismark_alignment_XXXsampXXX-%j.out
#SBATCH -e 2611_bismark_alignment_XXXsampXXX-%j.error

proj_dir_2018=/proj/uppstore2018152/
josh_dir=$proj_dir_2018"josh_bisul/"
genome_bismark=$josh_dir"genome/"
output_dir=$josh_dir"bismark_output_merged_2025/"

module load bioinfo-tools bismark/0.23.1 samtools

export TMPDIR=/scratch/$USER/$SLURM_JOB_ID
mkdir -p $TMPDIR

bismark -o $output_dir --basename XXXsampXXX -p 20 --genome $genome_bismark -1 XXXR1XXX -2 XXXR2XXX --temp_dir $TMPDIR

