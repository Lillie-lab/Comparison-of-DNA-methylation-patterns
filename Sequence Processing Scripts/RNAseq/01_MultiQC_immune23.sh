work_dir=/proj/uppstore2018152/josh_RNA/scripts
file_name=FastQC_M_loop.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J FastQC_M_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o FastQC_M_loop-%j.out
#SBATCH -e FastQC_M_loop-%j.error

seq_dir=/proj/snic2020-16-217/RNAseq_2023/X204SC23114220-Z01-F001/01.RawData


ls $seq_dir | grep "M" | while read d
do
#echo $d
sampname=`echo $d `
#echo $sampname
cp 1302_fastQC_XXXsampXXX.sh "1302_fastQC_"$sampname".sh"
sed -i "s|XXXsampXXX|$sampname|g" "1302_fastQC_"$sampname".sh"
sbatch  "1302_fastQC_"$sampname".sh"
done

work_dir=/proj/uppstore2018152/josh_RNA/scripts
file_name=1302_fastQC_XXXsampXXX.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 2
#SBATCH -t 1-00:00:00
#SBATCH -J 1302_fastQC_XXXsampXXX
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 1302_fastQC_XXXsampXXX.out
#SBATCH -e 1302_fastQC_XXXsampXXX.error   

module load bioinfo-tools FastQC/0.11.9

cd /proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/XXXsampXXX/

fastqc -t 2 *_paired.fastq.gz

mv *fastqc.html* /proj/uppstore2018152/josh_RNA/2024_FastQC

mv *fastqc.zip* /proj/uppstore2018152/josh_RNA/2024_FastQC

work_dir=/proj/uppstore2018152/josh_RNA/scripts
file_name=1302_multiQC_immune23.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 2
#SBATCH -t 1-00:00:00
#SBATCH -J 1302_MultiQC
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 1302_multiQC.out
#SBATCH -e 1302_multiQC.error   

module load bioinfo-tools MultiQC/1.12

cd /proj/uppstore2018152/josh_RNA/2023_FastQC_pretrim

multiqc .

