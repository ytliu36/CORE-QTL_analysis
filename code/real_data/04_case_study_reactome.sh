#!/usr/bin/env bash
#SBATCH --account=account_name
#SBATCH --job-name=coeQTL_oneSNP
#SBATCH --mail-type=END,FAIL
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=18:00:00
#SBATCH --output=Reactome_%A_%a.out
#SBATCH --array=1-889 ## 889 Reactome modules tested

set -eo pipefail

source /sulab/users/yli2635/miniconda3/etc/profile.d/conda.sh
conda activate coeQTL_combined

set -u

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

output_dir="/case_stucy_res_dir/"
r_script='04_case_study_reactome.R'

mkdir -p "$output_dir"

# SNP row is passed by the submission script.
# Every task in this array uses the same SNP.
n_snp=${1:?Please provide a SNP row between 1 and 75}

if [[ ! "$n_snp" =~ ^[0-9]+$ ]]; then
  echo "SNP row must be an integer." >&2
  exit 1
fi

if ((n_snp < 1 || n_snp > 75)); then
  echo "SNP row must be between 1 and 75." >&2
  exit 1
fi

# Each array task handles one of the 889 modules.
n_mod=${SLURM_ARRAY_TASK_ID}

echo "Array=${SLURM_ARRAY_JOB_ID} SNP_row=$n_snp module_index=$n_mod"

# The R script handles top5k filtering and exits successfully
# when a module has <=4 retained genes.
Rscript "$r_script" \
  --npara "$n_snp" \
  --nmod "$n_mod" \
  --out "$output_dir"