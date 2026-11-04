work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts
file_name=bismark_report_loop.sh



work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts
file_name=2809_bismark_report.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 10
#SBATCH -t 1-00:00:00
#SBATCH -J 2809_bismark_report
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2809_bismark_report-%j.out
#SBATCH -e 2809_bismark_report-%j.error

cd /proj/uppstore2018152/josh_bisul/bismark_output_2025

module load bioinfo-tools bismark/0.23.1 samtools

bismark2report

work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts
file_name=3101_converting_sam_to_bam.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 10
#SBATCH -t 12:00:00
#SBATCH -J 3101_converting_sam_to_bam
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 3101_converting_sam_to_bam.sh-%j.out
#SBATCH -e 3101_converting_sam_to_bam.sh-%j.error

cd /proj/uppstore2018152/josh_bisul/bismark_output

module load bioinfo-tools bismark/0.23.1 samtools

for file in *.sam.gz; do
    zcat "$file" | samtools view -S -b - > "${file%.sam.gz}.bam"
done



work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts
file_name=3101_bismark_summary.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 10
#SBATCH -t 1-00:00:00
#SBATCH -J 3101_bismark_summary
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 3101_bismark_summary-%j.out
#SBATCH -e 3101_bismark_summary-%j.error

cd /proj/uppstore2018152/josh_bisul/bismark_output

bam_files=$(ls *pe.bam)

module load bioinfo-tools bismark/0.23.1 samtools

bismark2summary $bam_files

[joshu381@rackham1 RRBS_scripts]$ ^C
[joshu381@rackham1 RRBS_scripts]$ cat 3110_converting_sam_to_bam.sh
#!/bin/bash

#SBATCH -A naiss2024-5-209
#SBATCH -p core
#SBATCH -n 10
#SBATCH -t 12:00:00
#SBATCH -J 3110_converting_sam_to_bam
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 3110_converting_sam_to_bam.sh-%j.out
#SBATCH -e 3110_converting_sam_to_bam.sh-%j.error

cd /proj/uppstore2018152/josh_bisul/RRBS_immune_2024_merged_non_directional

module load bioinfo-tools bismark/0.23.1 samtools

for file in *.sam.gz; do
    zcat "$file" | samtools view -S -b - > "${file%.sam.gz}.bam"
done





#!/bin/bash


#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 03:00:00
#SBATCH -J 3001_bismark_report_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 3001_bismark_report_loop-%j.out
#SBATCH -e 3001_bismark_report_loop-%j.error

output_dir=/proj/uppstore2018152/josh_bisul/bismark_output

ls $output_dir | grep "_pe.deduplicated.bismark.cov.gz" | while read d
do
#echo $d
sampname=`echo $d | cut -d "." -f 1`
echo $sampname
cp 3001_bismark_methylation_extraction_XXXsampXXX.sh "3001_bismark_methylation_extraction_"$sampname".sh"
sed -i "s|XXXsampXXX|$sampname|g" "3001_bismark_methylation_extraction_"$sampname".sh"
sbatch "3001_bismark_methylation_extraction_"$sampname".sh"
done