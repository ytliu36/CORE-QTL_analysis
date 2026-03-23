#!/bin/env bash
#SBATCH --account=account_name
#SBATCH --job-name=bench_alg
#SBATCH --mail-type=END,FAIL
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8gb  # Memory for each job
#SBATCH --time=12:00:00  # Time for each job
#SBATCH --output=Alg_%A_%a.out  # Output file for each array task
#SBATCH --array=1-1000

# activate conda environment
source /your_conda_dirctory/miniconda3/etc/profile.d/conda.sh
conda activate coeQTL_combined

# Set directories
simulation_dir="/simulation_dir/"
r_core_script="/your_code_directory/02_coeQTL_CORE.R"
r_spear_script="/your_code_directory/02_coeQTL_Spear.R"
py_mem_script="/your_code_directory/02_coeQTL_Mem.py"

# Get all unique base names (without _Exp.txt part)
base_names=($(ls "${simulation_dir}" | sed -n 's/_Exp.txt//p' | sort | uniq))

# Use the SLURM_ARRAY_TASK_ID to select the base name for this job
base_name="${base_names[$SLURM_ARRAY_TASK_ID-1]}"  # SLURM_ARRAY_TASK_ID starts at 1, so subtract 1 for zero-indexed arrays

# Run R script
Rscript ${r_core_script} --base ${base_name} --input ${simulation_dir} --out ${simulation_dir}

Rscript ${r_spear_script} --base ${base_name} --input ${simulation_dir} --out ${simulation_dir}

# Run python script
python ${py_mem_script} --base ${base_name} --input ${simulation_dir}
