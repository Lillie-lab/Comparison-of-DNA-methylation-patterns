work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts/2025
file_name=03_bismark_deduplicate_loop.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J 2809_bismark_deduplicate_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2809_bismark_deduplicate_loop-%j.out
#SBATCH -e 2809_bismark_deduplicate_loop-%j.error

output_dir=/proj/uppstore2018152/josh_bisul/bismark_output_2025

ls $output_dir | grep "_pe.bam" | while read d
do
#echo $d
sampname=`echo $d | cut -d "." -f 1`
echo $sampname
cp 2809_bismark_deduplicate_XXXsampXXX.sh "2809_bismark_deduplicate_"$sampname".sh"
sed -i "s|XXXsampXXX|$sampname|g" "2809_bismark_deduplicate_"$sampname".sh"
sbatch  "2809_bismark_deduplicate_"$sampname".sh"
done

work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts/2025
file_name=2809_bismark_deduplicate_XXXsampXXX.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 20
#SBATCH -t 12:00:00
#SBATCH -J 2809_bismark_deduplicate_XXXsampXXX
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2809_bismark_deduplicate_XXXsampXXX-%j.out
#SBATCH -e 2809_bismark_deduplicate_XXXsampXXX-%j.error

proj_dir_2020=/proj/uppmax2025-2-56/
proj_dir_2018=/proj/uppstore2018152/
josh_dir=$proj_dir_2018"josh_bisul/"
genome_bismark=$josh_dir"genome/"
sample_bismark=$josh_dir"datacp/"
output_dir=$josh_dir"bismark_output_2025/"

module load bioinfo-tools bismark/0.23.1 samtools

deduplicate_bismark --output_dir $output_dir --bam -p $output_dir"XXXsampXXX.bam"

