work_dir=/proj/uppstore2018152/josh_RNA/scripts
file_name=2901_STAR_mapping_loop.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J 2901_STAR_mapping_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2901_STAR_mapping_loop-%j.out
#SBATCH -e 2901_STAR_mapping_loop-%j.error


seq_dir=/proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/

ls $seq_dir | grep "M" | while read d
do
#echo $d
sampname=`echo $d `
#echo $sampname
cp 2901_STAR_mapping_XXXsampXXX.sh "2901_STAR_mapping_"$sampname".sh"
sed -i "s|XXXsampXXX|$sampname|g" "2901_STAR_mapping_"$sampname".sh"
sbatch  "2901_STAR_mapping_"$sampname".sh"
done

work_dir=/proj/uppstore2018152/josh_RNA/scripts
file_name=2901_STAR_mapping_XXXsampXXX.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 10
#SBATCH -t 1-00:00:00
#SBATCH -J 2901_STAR_mapping_XXXsampXXX
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2901_STAR_mapping_XXXsampXXX.sh-%j.out
#SBATCH -e 2901_STAR_mapping_XXXsampXXX.sh-%j.error

cd /proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/XXXsampXXX

index=/crex/proj/uppstore2018152/josh_RNA/STAR_generate_indices/

module load bioinfo-tools star

for R1 in /proj/uppstore2018152/RNAseq_2024/X204SC24113665-Z01-F001_02/02.RawData/XXXsampXXX/*1_paired.fastq.gz*
do
R2=${R1//1_paired.fastq.gz/2_paired.fastq.gz}

 STAR --runThreadN 40 \
    --genomeDir $index \
    --readFilesIn $R1 $R2 --outSAMtype BAM SortedByCoordinate \
    --quantMode TranscriptomeSAM \
    --readFilesCommand zcat \
    --outFilterMismatchNmax 8 \
    --outFileNamePrefix XXXsampXXX"_"
done






####NIKI script #####

#!/bin/bash -l

#SBATCH -A snic2021-22-931
#SBATCH -p core
#SBATCH -n 10
#SBATCH -t 2-00:00:00
#SBATCH -J star_mapping
#SBATCH --mail-type=ALL
#SBATCH --mail-user=niki.chondrelli@ebc.uu.se

module load bioinfo-tools star

index=/crex/proj/storage_bufo-transcr/analysis2021/2901_STAR/genome_indices/
#list of file locations###
FILES="/crex/proj/storage_bufo-transcr/raw_data/Sample_TF-2611-L-1-02
/crex/proj/storage_bufo-transcr/raw_data/Sample_TF-2611-L-1-17
/crex/proj/storage_bufo-transcr/raw_data/Sample_TF-2611-L-1-60
/crex/proj/storage_bufo-transcr/raw_data/Sample_TF-2611-L-1-93"

 
for f in $FILES
do
    echo $f
    base=$(basename $f)
    echo $base
###base is the XXXsampXXX###
    2901_STAR --runThreadN 40 \
    --genomeDir $index \
    --readFilesIn ${f}/*_R1_*_paired.fastq.gz ${f}/*_R2_*_paired.fastq.gz --outSAMtype BAM SortedByCoordinate \
    --quantMode TranscriptomeSAM \
    --readFilesCommand zcat \
    --outFilterMismatchNmax 8 \
    --outFileNamePrefix $base"_"
done

echo "done!"
