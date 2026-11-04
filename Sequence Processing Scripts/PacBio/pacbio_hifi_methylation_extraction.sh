work_dir=/proj/uppstore2018152/pacbio_sandlizard_2025/josh_meth/scripts
file_name=01_08_minimap_pbmm2_index.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 10
#SBATCH -t 05:00:00
#SBATCH -J 01_08_minimap_pbmm2_index
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 01_08_minimap_pbmm2_index-%j.out
#SBATCH -e 01_08_minimap_pbmm2_index-%j.error

cd /proj/uppstore2018152/pacbio_sandlizard_2025/josh_meth/index
module load bioinfo-tools conda
module load bioinfo-tools pbmm2

pbmm2 index /proj/uppstore2018152/josh_bisul/genome/GCF_009819535.1_rLacAgi1.pri_genomic.fa GCF_009819535.1_rLacAgi1.pri_genomic.mmi



work_dir=/proj/uppstore2018152/pacbio_sandlizard_2025/josh_meth/scripts
file_name=01_08_minimap_pbmm2_map.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 20
#SBATCH -t 1-00:00:00
#SBATCH -J 01_08_minimap_pbmm2_map
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 01_08_minimap_pbmm2_map-%j.out
#SBATCH -e 01_08_minimap_pbmm2_map-%j.error

cd /proj/uppstore2018152/pacbio_sandlizard_2025/josh_meth/output
module load bioinfo-tools conda
module load bioinfo-tools pbmm2
source conda_init.sh

conda activate
index=/proj/uppstore2018152/pacbio_sandlizard_2025/josh_meth/index
input=/proj/uppstore2018152/pacbio_sandlizard_2025/DataDelivery_2025-03-14_16-18-23_ugc00400_download/files/pr_173/hifidata/pr_173_001
output=/proj/uppstore2018152/pacbio_sandlizard_2025/output

pbmm2 align $index/GCF_009819535.1_rLacAgi1.pri_genomic.mmi $input/m84045_250221_170159_s4.hifi_reads.bc2159.bam

#intermeditate steps#
#.out file is the aligned file, needs tobe renamed to .out.aligned.bam
work_dir=/proj/uppstore2018152/pacbio_sandlizard_2025/josh_meth/scripts
file_name=sort_bam.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 20
#SBATCH -t 1-00:00:00
#SBATCH -J sort_bam
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o sort_bam-%j.out
#SBATCH -e sort_bam-%j.error

cd /proj/uppstore2018152/pacbio_sandlizard_2025/josh_meth/output
module load bioinfo-tools samtools

samtools sort -@ 10 -o m84045_250221_170159_s4.hifi_reads.bc2159.out.aligned.sorted.bam \
  m84045_250221_170159_s4.hifi_reads.bc2159.out.aligned.bam
samtools index m84045_250221_170159_s4.hifi_reads.bc2159.out.aligned.sorted.bam


work_dir=/proj/uppstore2018152/pacbio_sandlizard_2025/josh_meth/scripts
file_name=01_08_cpg_scores_extraction.sh
conda create -n pb-cpg-tools -c bioconda pb-cpg-tools


#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 20
#SBATCH -t 1-00:00:00
#SBATCH -J 01_08_cpg_scores_extraction
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 01_08_cpg_scores_extraction-%j.out
#SBATCH -e 01_08_cpg_scores_extraction-%j.error

cd /proj/uppstore2018152/pacbio_sandlizard_2025/josh_meth/output
module load bioinfo-tools conda
source conda_init.sh

index=/proj/uppstore2018152/pacbio_sandlizard_2025/josh_meth/index
input=/proj/uppstore2018152/pacbio_sandlizard_2025/DataDelivery_2025-03-14_16-18-23_ugc00400_download/files/pr_173/hifidata/pr_173_001
output=/proj/uppstore2018152/pacbio_sandlizard_2025/josh_meth/output

conda activate pb-cpg-tools
aligned_bam_to_cpg_scores \
  --bam $output/m84045_250221_170159_s4.hifi_reads.bc2159.out.aligned.sorted.bam \
  --ref $index/GCF_009819535.1_rLacAgi1.pri_genomic.mmi \
  --output-prefix m84045_250221_170159_s4.hifi_reads.bc2159.pbmm2 \
  --threads 8
  