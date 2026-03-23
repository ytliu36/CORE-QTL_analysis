#!/bin/env bash
#SBATCH --account=account_name
#SBATCH --job-name=sim
#SBATCH --mail-type=END,FAIL
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=5gb  # Memory for each job
#SBATCH --time=1:00:00  # Time for each job
#SBATCH --output=sim_%A_%a.out
#SBATCH --array=1-1000

# activate conda environment
source /your_conda_dirctory/miniconda3/etc/profile.d/conda.sh
conda activate coeQTL_combined

# Set working directory
workDir="/your_working_directory"
outDir="/your_working_directory/simulation_dir/"

# Use the array task ID to specify the sim run
n_sim=${SLURM_ARRAY_TASK_ID}

cd "${workDir}"
mkdir -p "${outDir}"

Rscript 01_simulation.R --sim ${n_sim}   --mu 100  --prop_gene 1 --rho 0.5 --out "${outDir}"

# mu options: 100, 200, 400, 800, 1600, 3200
# prop_gene and rho can be tuned as long as the total correlation <=1