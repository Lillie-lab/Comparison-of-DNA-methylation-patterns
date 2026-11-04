work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=02_fastQC_RRBS_loop.sh

#!/bin/bash

#SBATCH -A naiss2024-5-209
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J 02_fastQC_RRBS_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 02_fastQC_RRBS_loop-%j.out
#SBATCH -e 02_fastQC_RRBS_loop-%j.error

seq_dir=/proj/uppstore2018152/delivery2024_sandlizard_RRBS_1/DataDelivery_2024-07-04_10-42-36_snpseq00877/files/XD-3970/20240612_LH00179_0092_B22KNJNLT3/


ls $seq_dir | grep "Sample_XD" | while read d
do
#echo $d
sampname=`echo $d `
#echo $sampname
cp 1610_fastQC_XXXsampXXX.sh "1610_fastQC_"$sampname".sh"
sed -i "s|XXXsampXXX|$sampname|g" "1610_fastQC_"$sampname".sh"
sbatch  "1610_fastQC_"$sampname".sh"
done

work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=1610_fastQC_XXXsampXXX.sh

#!/bin/bash

#SBATCH -A naiss2024-5-209
#SBATCH -p core
#SBATCH -n 2
#SBATCH -t 01:00:00
#SBATCH -J 1610_fastQC_XXXsampXXX
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 1610_fastQC_XXXsampXXX.out
#SBATCH -e 1610_fastQC_XXXsampXXX.error   

module load bioinfo-tools FastQC/0.11.9

cd /proj/uppstore2018152/delivery2024_sandlizard_RRBS_1/DataDelivery_2024-07-04_10-42-36_snpseq00877/files/XD-3970/20240612_LH00179_0092_B22KNJNLT3/XXXsampXXX/

fastqc -t 2 *_paired.fastq.gz

mv *fastqc.html* /proj/uppstore2018152/josh_bisul/RRBS_immune_2024_FastQC_snpseq00877

mv *fastqc.zip* /proj/uppstore2018152/josh_bisul/RRBS_immune_2024_FastQC_snpseq00877

work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=02_multiQC_RRBS_immune23.sh

#!/bin/bash

#SBATCH -A naiss2024-5-209
#SBATCH -p core
#SBATCH -n 2
#SBATCH -t 01:00:00
#SBATCH -J 1610_MultiQC
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 1610_multiQC.out
#SBATCH -e 1610_multiQC.error   

module load bioinfo-tools MultiQC/1.12

cd /proj/uppstore2018152/josh_bisul/RRBS_immune_2024_FastQC_snpseq00877

multiqc .
