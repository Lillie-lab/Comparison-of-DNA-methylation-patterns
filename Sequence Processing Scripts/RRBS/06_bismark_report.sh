work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=06_bismark_report.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 03:00:00
#SBATCH -J 06_bismark_report
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 06_bismark_report-%j.out
#SBATCH -e 06_bismark_report-%j.error

cd /proj/uppstore2018152/josh_bisul/RRBS_immune25

module load bioinfo-tools bismark/0.23.1 samtools

bismark2report
