work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=2809_trim_galore_loop.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J 2809_trim_galore_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2809_trim_galore_loop-%j.out
#SBATCH -e 2809_trim_galore_loop-%j.error

# Define the directory containing your sequence files
seq_dir=/proj/uppstore2018152/delivery2025_sandlizard_RRBS/DataDelivery_2025-09-26_13-08-08_snpseq01383_download/files/YH-4392/20250905_LH00179_0357_B232YTYLT4/

# Loop through each sample in the directory
ls $seq_dir | grep "Sample_YH" | while read d
do
    # Set sample name based on the directory name
    sampname=`echo $d`

    # Copy the template script and adjust for the specific sample
    cp 2809_TRIM_GALORE_XXXsampXXX.sh "2809_TRIM_GALORE_${sampname}.sh"
    sed -i "s|XXXsampXXX|$sampname|g" "2809_TRIM_GALORE_${sampname}.sh"

    # Submit the job
    sbatch "2809_TRIM_GALORE_${sampname}.sh"
done

work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=2809_TRIM_GALORE_XXXsampXXX.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 10  # Using 10 threads
#SBATCH -t 02:00:00  # Adjust time if needed
#SBATCH -J 2809_TRIM_GALORE_XXXsampXXX
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2809_TRIM_GALORE_XXXsampXXX-%j.out
#SBATCH -e 2809_TRIM_GALORE_XXXsampXXX-%j.error

# Load necessary modules
module load bioinfo-tools
module load TrimGalore

# Define directories
indir=/proj/uppstore2018152/delivery2025_sandlizard_RRBS/DataDelivery_2025-09-26_13-08-08_snpseq01383_download/files/YH-4392/20250905_LH00179_0357_B232YTYLT4/XXXsampXXX
outdir=/proj/uppstore2018152/josh_bisul/RRBS_trimmed/XXXsampXXX
mkdir -p $outdir

# Set scratch directory
export TMPDIR=/scratch/$USER/$SLURM_JOB_ID
mkdir -p $TMPDIR

# Copy input FASTQs to TMPDIR
cp $indir/*R1_001.fastq.gz $indir/*R2_001.fastq.gz $TMPDIR/
cd $TMPDIR

# Run Trim Galore on local scratch
for R1 in *R1_001.fastq.gz; do
    R2=${R1//R1_001.fastq.gz/R2_001.fastq.gz}

    if [[ ! -f $R2 ]]; then
        echo "Warning: missing R2 for $R1" >&2
        continue
    fi

    trim_galore \
        --paired \
        --rrbs \
        --non_directional \
        --cores 10 \
        --fastqc \
        -o $TMPDIR \
        $R1 $R2
done

# Copy results back to project directory
cp $TMPDIR/* $outdir/

# Clean up scratch
rm -rf $TMPDIR

work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=moving_fastqc_loop.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J moving_fastqc_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o moving_fastqc_loop-%j.out
#SBATCH -e moving_fastqc_loop-%j.error

# Define the directory containing your sequence files
seq_dir=/proj/uppstore2018152/josh_bisul/RRBS_trimmed/

# Loop through each sample in the directory
ls $seq_dir | grep "Sample_YH" | while read d
do
    # Set sample name based on the directory name
    sampname=`echo $d`

    # Copy the template script and adjust for the specific sample
    cp 2809_mv_fastqc_XXXsampXXX.sh "2809_mv_fastqc_${sampname}.sh"
    sed -i "s|XXXsampXXX|$sampname|g" "2809_mv_fastqc_${sampname}.sh"

    # Submit the job
    sbatch "2809_mv_fastqc_${sampname}.sh"
done

work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=2809_mv_fastqc_XXXsampXXX.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1  # Using 10 threads
#SBATCH -t 01:00:00  # Adjust time if needed
#SBATCH -J 2809_mv_fastqc_XXXsampXXX
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2809_mv_fastqc_XXXsampXXX-%j.out
#SBATCH -e 2809_mv_fastqc_XXXsampXXX-%j.error


# Change directory to the sample's folder
cd /proj/uppstore2018152/josh_bisul/RRBS_trimmed/XXXsampXXX

mv *fastqc.html* /proj/uppstore2018152/josh_bisul/RRBS_trimmed/multiqc_trim_galore
mv *fastqc.zip* /proj/uppstore2018152/josh_bisul/RRBS_trimmed/multiqc_trim_galore

work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=02_multiQC_RRBS_immune24.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 2
#SBATCH -t 01:00:00
#SBATCH -J 2809_MultiQC
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2809_multiQC.out
#SBATCH -e 2809_multiQC.error   

module load bioinfo-tools MultiQC/1.12

cd /proj/uppstore2018152/josh_bisul/RRBS_trimmed/multiqc_trim_galore
multiqc .

#####cutadapt#####

work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=cutadpt_loop.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J cutadpt_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o cutadpt_loop-%j.out
#SBATCH -e cutadpt_loop-%j.error

# Define the directory containing your sequence files
seq_dir=/proj/uppstore2018152/josh_bisul/RRBS_trimmed/

# Loop through each sample in the directory
ls $seq_dir | grep "Sample_YH" | while read d
do
    # Set sample name based on the directory name
    sampname=`echo $d`

    # Copy the template script and adjust for the specific sample
    cp 2809_cutadpt_loop_XXXsampXXX.sh "2809_cutadpt_loop_${sampname}.sh"
    sed -i "s|XXXsampXXX|$sampname|g" "2809_cutadpt_loop_${sampname}.sh"

    # Submit the job
    sbatch "2809_cutadpt_loop_${sampname}.sh"
done

work_dir=/proj/uppstore2018152/josh_bisul/RRBS_scripts
file_name=2809_cutadpt_loop_XXXsampXXX.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 20  # Using 10 threads
#SBATCH -t 02:00:00  # Adjust time if needed
#SBATCH -J 2809_cutadpt_loop_XXXsampXXX
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2809_cutadpt_loop_XXXsampXXX-%j.out
#SBATCH -e 2809_cutadpt_loop_XXXsampXXX-%j.error

# Load necessary modules
module load bioinfo-tools
module load cutadapt

# Change directory to the sample's folder
cd /proj/uppstore2018152/josh_bisul/RRBS_trimmed/XXXsampXXX

# Loop through the R1 files 
for R1 in *R1_001_val_1.fq.gz
do
    # Define the corresponding R2 file (-u for R1 and -U for R2) cutting the first 5bp and last 3bp from all reads
    R2=${R1//R1_001_val_1.fq.gz/R2_001_val_2.fq.gz}
    cutadapt -u 5 -u -3 -U 5 -U -3 -o XXXsampXXX_R1_cut.fastq.gz -p XXXsampXXX_R2_cut.fastq.gz $R1 $R2
done
