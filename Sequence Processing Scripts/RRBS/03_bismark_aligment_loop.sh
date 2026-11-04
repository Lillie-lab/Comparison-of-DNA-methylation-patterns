work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=03_bismark_alignment_loop.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J 03_bismark_alignment_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 03_bismark_alignment_loop-%j.out
#SBATCH -e 03_bismark_alignment_loop-%j.error


seq_dir=/proj/uppstore2018152/josh_bisul/RRBS_trimmed/

ls $seq_dir | grep "Sample_YH" | while read d
do
#echo $d
sampname=`echo $d `
#echo $sampname
r1=`find $seq_dir$d -name "*_R1_cut.fastq.gz"`
r2=`find $seq_dir$d -name "*_R2_cut.fastq.gz"`
cp 2809_bismark_alignment_XXXsampXXX.sh "2809_bismark_alignment_"$sampname".sh"
sed -i "s|XXXsampXXX|$sampname|g" "2809_bismark_alignment_"$sampname".sh"
sed -i "s|XXXR1XXX|$r1|g" "2809_bismark_alignment_"$sampname".sh"
sed -i "s|XXXR2XXX|$r2|g" "2809_bismark_alignment_"$sampname".sh"
sbatch  "2809_bismark_alignment_"$sampname".sh"
done


work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=2809_bismark_alignment_XXXsampXXX.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 20
#SBATCH -t 2-00:00:00
#SBATCH -J 2809_bismark_alignment_XXXsampXXX
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2809_bismark_alignment_XXXsampXXX-%j.out
#SBATCH -e 2809_bismark_alignment_XXXsampXXX-%j.error

seq_dir=/proj/uppstore2018152/josh_bisul/RRBS_trimmed/XXXsampXXX
cd $seq_dir
genome_bismark=/proj/uppstore2018152/josh_bisul/genome
output_dir=/proj/uppstore2018152/josh_bisul/RRBS_immune25
module load bioinfo-tools bismark/0.23.1 samtools

export TMPDIR=/scratch/$USER/$SLURM_JOB_ID
mkdir -p $TMPDIR

bismark --non_directional -o $output_dir --basename XXXsampXXX -p 4 --genome $genome_bismark -1 XXXR1XXX -2 XXXR2XXX --temp_dir $TMPDIR




##looser mapping and unmapped and ambiguous reads
--score_min L,0,-0.6 --unmapped --ambiguous