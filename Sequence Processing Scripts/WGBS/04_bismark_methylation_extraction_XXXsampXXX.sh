work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts
file_name=04_bismark_methylation_extraction_loop.sh

#!/bin/bash


#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J 2809_bismark_methylation_extraction_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2809_bismark_methylation_extraction_loop-%j.out
#SBATCH -e 2809_bismark_methylation_extraction_loop-%j.error

output_dir=/proj/uppstore2018152/josh_bisul/bismark_output_2025

ls $output_dir | grep "_pe.deduplicated.bam" | while read d
do
#echo $d
sampname=`echo $d | cut -d "." -f 1`
echo $sampname
cp 2809_bismark_methylation_extraction_XXXsampXXX.sh "2809_bismark_methylation_extraction_"$sampname".sh"
sed -i "s|XXXsampXXX|$sampname|g" "2809_bismark_methylation_extraction_"$sampname".sh"
sbatch "2809_bismark_methylation_extraction_"$sampname".sh"
done

work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts
file_name=2809_bismark_methylation_extraction_XXXsampXXX.sh

#!/bin/bash


#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 20
#SBATCH -t 02-00:00:00
#SBATCH -J 2809_bismark_methylation_extraction_XXXsampXXX
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2809_bismark_methylation_extraction_XXXsampXXX-%j.out
#SBATCH -e 2809_bismark_methylation_extraction_XXXsampXXX-%j.error

proj_dir_2020=/proj/uppmax2025-2-56/
proj_dir_2018=/proj/uppstore2018152/
josh_dir=$proj_dir_2018"josh_bisul/"
genome_bismark=$josh_dir"genome/"
sample_bismark=$josh_dir"datacp/"
output_dir=$josh_dir"bismark_output_2025/"

module load bioinfo-tools bismark/0.23.1 samtools

bismark_methylation_extractor --ignore 10 --ignore_r2 10 --ignore_3prime 1 --ignore_3prime_r2 1 -o $output_dir --gzip --bedGraph -p $output_dir"XXXsampXXX.deduplicated.bam"

