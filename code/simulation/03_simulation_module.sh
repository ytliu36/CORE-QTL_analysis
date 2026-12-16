#!/bin/bash
#SBATCH --account=account_name
#SBATCH --job-name=50gene_null
#SBATCH --mail-type=END,FAIL
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8gb
#SBATCH --time=2:00:00
#SBATCH --output=sim_%A_%a.out
#SBATCH --array=1-1000

# activate conda environment
source /your_conda_dirctory/miniconda3/etc/profile.d/conda.sh
conda activate coeQTL_combined

workDir="/your_working_directory"
outDir="/your_working_directory/simulation_dir/"

cd "${workDir}"
mkdir -p "${outDir}"

### Use this for module simulation for null & alternative
Rscript 03_simulation_module.R \
--sim "${SLURM_ARRAY_TASK_ID}" \
--n_gene 10 \
--mu 200 \
--theta_mode fixed \
--prop_gene 0 \
--rho 0 \
--seed 42 \
--out "${outDir}"

### Use this for module simulation for sparsity
Rscript 04_simulation_module_sparse.R \
  --sim "${SLURM_ARRAY_TASK_ID}" \
  --n_gene 30 \
  --mu 200 \
  --prop_gene 0.1 \
  --zero_prop 0.8 \
  --mask_seed 42 \
  --out "${outDir}"