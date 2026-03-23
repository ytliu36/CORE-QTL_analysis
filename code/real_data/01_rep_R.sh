#!/bin/env bash
#SBATCH --account=account_name
#SBATCH --job-name=real_rep
#SBATCH --mail-type=END,FAIL
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16gb  # Memory for each job
#SBATCH --time=24:00:00  # Time for each job
#SBATCH --output=Real_%A_%a.out  # Output file for each array task
#SBATCH --array=1-20  # This specifies the job array, here for 20 eQTLs

# activate conda environment
source /your_conda_dirctory/miniconda3/etc/profile.d/conda.sh
conda activate coeQTL_combined

# Set directories
output_dir="/replication_res_dir/"
input_dir="/replication_res_dir/"
r_script="01_rep_ROS_CORE.R"

# Use the SLURM_ARRAY_TASK_ID to select the base name for this job
n_para=${SLURM_ARRAY_TASK_ID}

# Run R script
Rscript ${r_script} --npara ${n_para} --input ${input_dir} --out ${output_dir}

# This bash could be used for running 01_rep_ROS_CORE.R, 01_rep_MIT_CORE.R, 01_rep_ROS_Spear.R and 01_rep_MIT_Spear.R