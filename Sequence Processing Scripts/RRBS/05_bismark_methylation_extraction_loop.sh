work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=05_bismark_methylation_extraction_loop.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J 05_bismark_methylation_extraction_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 05_bismark_methylation_extraction_loop-%j.out
#SBATCH -e 05_bismark_methylation_extraction_loop-%j.error

output_dir=/proj/uppstore2018152/josh_bisul/RRBS_immune25

ls $output_dir | grep "_pe.sam.gz" | while read d
do
echo $d
sampname=`echo $d | cut -d "." -f 1`
echo $sampname
cp 2909_bismark_methylation_extraction_XXXsampXXX.sh "2909_bismark_methylation_extraction_"$sampname".sh"
sed -i "s|XXXsampXXX|$sampname|g" "2909_bismark_methylation_extraction_"$sampname".sh"
sbatch  "2909_bismark_methylation_extraction_"$sampname".sh"
done

work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=2909_bismark_methylation_extraction_XXXsampXXX.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 20
#SBATCH -t 05:00:00
#SBATCH -J 2909_bismark_methylation_extraction_XXXsampXXX
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2909_bismark_methylation_extraction_XXXsampXXX-%j.out
#SBATCH -e 2909_bismark_methylation_extraction_XXXsampXXX-%j.error


input_dir=/proj/uppstore2018152/josh_bisul/RRBS_immune25/
output_dir=/proj/uppstore2018152/josh_bisul/RRBS_immune25/

module load bioinfo-tools bismark/0.23.1 samtools

bismark_methylation_extractor --parallel 20 -p -o $output_dir --gzip --bedGraph $input_dir"XXXsampXXX.sam.gz"

