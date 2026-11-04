work_dir=/proj/uppstore2018152/josh_RNA/scripts
file_name=Trimmomatic_loop.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J 1302_Trimmomatic_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 1302_Trimmomatic_loop-%j.out
#SBATCH -e 1302_Trimmomatic_loop-%j.error


seq_dir=/proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/

ls $seq_dir | grep "M" | while read d
do
#echo $d
sampname=`echo $d `
#echo $sampname
cp 1302_TRIM_XXXsampXXX.sh "1302_TRIM_"$sampname".sh"
sed -i "s|XXXsampXXX|$sampname|g" "1302_TRIM_"$sampname".sh"
sbatch  "1302_TRIM_"$sampname".sh"
done

work_dir=/proj/uppstore2018152/josh_RNA/scripts
file_name=1302_TRIM_XXXsampXXX.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 10
#SBATCH -t 01:00:00
#SBATCH -J 1302_TRIM_XXXsampXXX.sh
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 1302_TRIM_XXXsampXXX.sh-%j.out
#SBATCH -e 1302_TRIM_XXXsampXXX.sh-%j.error

cd /proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/XXXsampXXX

module load bioinfo-tools
module load trimmomatic/0.39

for R1 in /proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/XXXsampXXX/*1.fq.gz*
do
	R2=${R1//1.fq.gz/2.fq.gz}
	R1paired=${R1//.fq.gz/_paired.fastq.gz} 
	R1unpaired=${R1//.fq.gz/_unpaired.fastq.gz}
   	R2paired=${R2//.fq.gz/_paired.fastq.gz}
	R2unpaired=${R2//.fq.gz/_unpaired.fastq.gz}	
	java -jar $TRIMMOMATIC_HOME/trimmomatic.jar PE \
		-threads 10 \
		-phred33 \
		$R1 \
		$R2 \
		$R1paired \
		$R1unpaired \
		$R2paired \
		$R2unpaired \
		ILLUMINACLIP:/proj/uppstore2018152/josh_RNA/scripts/2024_adaptors_RNA.fa:2:30:10:2:true \

done


java -jar $TRIMMOMATIC_HOME/trimmomatic.jar PE -threads 10 -phred33 /proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/F2/F2_EKRN230066816-1A_22GWC7LT3_L8_1.fq.gz /proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/F2/F2_EKRN230066816-1A_22GWC7LT3_L8_2.fq.gz /proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/F2/test_pairedR1 /proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/F2/test_unpairedR1 /proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/F2/test_pairedR2 /proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/F2/test_unpairedR2 ILLUMINACLIP:/proj/uppstore2018152/josh_RNA/scripts/adaptors_RNA.fa:2:30:10:2:true
