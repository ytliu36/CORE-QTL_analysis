#!/bin/bash
#SBATCH --account=account_name
#SBATCH --job-name=real_case
#SBATCH --mail-type=END,FAIL
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=32gb  # Memory for each job
#SBATCH --time=12:00:00  # Time for each job
#SBATCH --output=rmem_%A_%a.out  # Output file for each array task
#SBATCH --array=0-74  # This specifies the job array, 0-999 for permutation

# activate conda environment
source /your_conda_dirctory/miniconda3/etc/profile.d/conda.sh
conda activate coeQTL_combined

# Set directories
input_dir="/case_study_res_dir/" #or "/permutation_res_dir/" for permutation
py_script="03_case_study_Mem.py" # or "02_perm_Mem.R" for permutation

# Use the SLURM_ARRAY_TASK_ID to select the base name for this job
base_name=${SLURM_ARRAY_TASK_ID}

# Run R script
python ${py_script} --base ${base_name} --input ${input_dir}