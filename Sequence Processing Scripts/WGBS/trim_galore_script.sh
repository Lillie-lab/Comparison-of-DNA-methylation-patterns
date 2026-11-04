work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts/2025
file_name=trim_galore_loop.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -J 2511_trim_galore_loop
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2511_trim_galore_loop-%j.out
#SBATCH -e 2511_trim_galore_loop-%j.error

# Define the directory containing your sequence files
seq_dir=/proj/uppstore2018152/delivery2025_sandlizard_WGBS_merged/merged_data_WGBS_immune_2025

# Loop through each sample in the directory
ls $seq_dir | grep "Sample_" | while read d
do
    # Set sample name based on the directory name
    sampname=`echo $d`

    # Copy the template script and adjust for the specific sample
    cp 2511_TRIM_GALORE_XXXsampXXX.sh "2511_TRIM_GALORE_${sampname}.sh"
    sed -i "s|XXXsampXXX|$sampname|g" "2511_TRIM_GALORE_${sampname}.sh"

    # Submit the job
    sbatch "2511_TRIM_GALORE_${sampname}.sh"
done

work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts/2025
file_name=2511_TRIM_GALORE_XXXsampXXX.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 10  # Using 10 threads
#SBATCH -t 02:00:00  # Adjust time if needed
#SBATCH -J 2511_TRIM_GALORE_XXXsampXXX
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2511_TRIM_GALORE_XXXsampXXX-%j.out
#SBATCH -e 2511_TRIM_GALORE_XXXsampXXX-%j.error

# Load necessary modules
module load bioinfo-tools
module load TrimGalore

# Change directory to the sample's folder
cd /proj/uppstore2018152/delivery2025_sandlizard_WGBS_merged/merged_data_WGBS_immune_2025/XXXsampXXX

# Loop through the R1 files (Trim Galore will automatically handle paired-end reads)
for R1 in *R1.fastq.gz
do
    # Define the corresponding R2 file
    R2=${R1//R1.fastq.gz/R2.fastq.gz}

    # Run Trim Galore for paired-end reads
    trim_galore \
        --paired \
        --cores 10 \
        --fastqc \
        $R1 $R2
done

work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts/2025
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
seq_dir=/proj/uppstore2018152/delivery2025_sandlizard_WGBS_merged/merged_data_WGBS_immune_2025/

# Loop through each sample in the directory
ls $seq_dir | grep "Sample_" | while read d
do
    # Set sample name based on the directory name
    sampname=`echo $d`

    # Copy the template script and adjust for the specific sample
    cp 2511_mv_fastqc_XXXsampXXX.sh "2511_mv_fastqc_${sampname}.sh"
    sed -i "s|XXXsampXXX|$sampname|g" "2511_mv_fastqc_${sampname}.sh"

    # Submit the job
    sbatch "2511_mv_fastqc_${sampname}.sh"
done

work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts/2025
file_name=2511_mv_fastqc_XXXsampXXX.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 1  # Using 10 threads
#SBATCH -t 01:00:00  # Adjust time if needed
#SBATCH -J 2511_mv_fastqc_XXXsampXXX
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2511_mv_fastqc_XXXsampXXX-%j.out
#SBATCH -e 2511_mv_fastqc_XXXsampXXX-%j.error


# Change directory to the sample's folder
cd /proj/uppstore2018152/delivery2025_sandlizard_WGBS_merged/merged_data_WGBS_immune_2025/XXXsampXXX

mv *fastqc.html* /proj/uppstore2018152/delivery2025_sandlizard_WGBS_merged/merged_data_WGBS_immune_2025/multiqc_trim_galore
mv *fastqc.zip* /proj/uppstore2018152/delivery2025_sandlizard_WGBS_merged/merged_data_WGBS_immune_2025/multiqc_trim_galore

work_dir=/proj/uppstore2018152/josh_bisul/WGBS_scripts/2025
file_name=2511_multiQC_WGBS.sh

#!/bin/bash

#SBATCH -A uppmax2025-2-56
#SBATCH -p core
#SBATCH -n 2
#SBATCH -t 01:00:00
#SBATCH -J 2511_MultiQC_WGBS
#SBATCH --mail-type=all
#SBATCH --mail-user=joshua.hufton@ebc.uu.se
#SBATCH -o 2511_multiQC_WGBS.out
#SBATCH -e 2511_multiQC_WGBS.error   

module load bioinfo-tools MultiQC/1.12

cd /proj/uppstore2018152/delivery2025_sandlizard_WGBS_merged/merged_data_WGBS_immune_2025/multiqc_trim_galore

multiqc .

