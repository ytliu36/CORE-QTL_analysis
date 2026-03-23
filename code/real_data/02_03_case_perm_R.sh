#!/bin/env bash
#SBATCH --account=account_name
#SBATCH --job-name=real_case
#SBATCH --mail-type=END,FAIL
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=20gb  # Memory for each job
#SBATCH --time=12:00:00  # Time for each job
#SBATCH --output=Real_%A_%a.out  # Output file for each array task
#SBATCH --array=1-75# This specifies the job array, if permutation then 1-1000

# activate conda environment
source /your_conda_dirctory/miniconda3/etc/profile.d/conda.sh
conda activate coeQTL_combined

# Set directories
output_dir="/case_stucy_res_dir/" # or "/permutation_res_dir" for permutation
r_script="03_case_study_CORE.R" # or "03_case_study_Spear.R", "02_perm_CORE.R", "02_perm_Spear.R" 

n_snp=${SLURM_ARRAY_TASK_ID}

# Run R script
Rscript ${r_script} --nmod 1 --npara ${n_snp} --out ${output_dir} # nmod 1-5 for case study, 1 and 5 for permutation

